# Skill must be computed within one model, then aggregated ####

# Regression test for the error found 2026-12-21 (plan_skillRevision.md, notebook.md):
# pl2_fitErrorProfiles.R computed each offset bin's skill over the held-out predictions of
# several forests pooled into one set of rows. When the forests differ and contribute
# different shares of raised-bog and absence rows to a bin, the pooled numbers show skill
# no forest has (in the warm bin: pooled recall 0.57 / FPR 0.36 / AUC 0.69, per forest
# about 0.20 / 0.26 / 0.51).
#
# The synthetic case below reproduces that structure with two models that have NO skill:
# model A calls everything raised bog, model B calls nothing, and each one's score is
# independent of the class. A holds most of the bin's raised-bog rows and few of its
# absences. Pooled, the bin looks skilful; per model, it is at chance.
#
# Run on its own (Rscript --vanilla tools/check_skill_aggregation.R, from the repository
# root): stops at the first failed assertion. tools/audit_checks.R sources it inside a
# check (after its own source() of R/config.R and R/functions.R), so a failure shows in
# the digest.

check_skill_aggregation <- function() {
  set.seed(1)
  levels <- RESPONSE_LEVELS

  # Two chance-level models in one bin. Scores are drawn without regard to class; A's are
  # high (it calls bog), B's are low (it calls nonpeat).
  one_model <- function(model, n_bog, n_abs, bog_score) {
    n <- n_bog + n_abs
    p_bog <- if (bog_score == "high") runif(n, 0.6, 0.9) else runif(n, 0.05, 0.3)
    p_non <- (1 - p_bog) * 0.7
    tibble::tibble(
      model = model,
      bin = 1L,
      response = factor(rep(c("bog", "nonpeat"), c(n_bog, n_abs)), levels = levels),
      prob_nonpeat = p_non,
      prob_otherpeat = 1 - p_bog - p_non,
      prob_bog = p_bog
    )
  }
  pred <- dplyr::bind_rows(
    one_model("A", n_bog = 700, n_abs = 300, bog_score = "high"),
    one_model("B", n_bog = 300, n_abs = 700, bog_score = "low")
  )
  pred$pred_class <- factor(
    levels[max.col(as.matrix(pred[, c("prob_nonpeat", "prob_otherpeat", "prob_bog")]),
                   ties.method = "first")],
    levels = levels
  )

  # The trap is real: pooled over both models, the bin looks skilful.
  pooled_auc <- calculate_ovr_auc(pred$prob_bog, pred$response == "bog")
  stopifnot(pooled_auc > 0.65)

  # 1. Per model: one row each, at chance.
  per_model <- skill_by_model(pred, model = "model", by = "bin")
  stopifnot(
    nrow(per_model) == 2,
    setequal(per_model$model, c("A", "B")),
    all(abs(per_model$auc_bog - 0.5) < 0.06),
    all(abs(per_model$recall_bog - per_model$fpr_bog) < 0.05)
  )

  # 2. The aggregate the pipeline reports is at chance too.
  agg <- aggregate_skill(per_model, by = "bin", min_pos = 30, min_neg = 30)
  stopifnot(
    nrow(agg) == 1,
    agg$n_models == 2,
    abs(agg$auc_bog - 0.5) < 0.05,
    abs(agg$recall_bog - agg$fpr_bog) < 0.05
  )

  # 3. The low-level metric functions refuse rows from more than one model.
  refuses <- function(expr) inherits(tryCatch(expr, error = function(e) e), "error")
  stopifnot(
    refuses(calculate_ovr_auc(pred$prob_bog, pred$response == "bog", model = pred$model)),
    refuses(calculate_multiclass_metrics(
      predicted_class = pred$pred_class, true_class = pred$response,
      predicted_prob = as.matrix(pred[, c("prob_nonpeat", "prob_otherpeat", "prob_bog")]) |>
        `colnames<-`(levels),
      levels = levels, model = pred$model
    ))
  )

  # 4. A model-bin below the minimum does not enter the aggregate, and says so.
  thin <- dplyr::bind_rows(
    pred,
    one_model("C", n_bog = 10, n_abs = 500, bog_score = "high") |>
      dplyr::mutate(pred_class = factor("bog", levels = levels))
  )
  agg_thin <- aggregate_skill(
    skill_by_model(thin, model = "model", by = "bin"),
    by = "bin", min_pos = 30, min_neg = 30
  )
  stopifnot(agg_thin$n_models == 2, agg_thin$n_models_excluded == 1)

  # 5. Per-metric eligibility: C has too few raised-bog rows for recall and AUC but enough
  # absences for the false-positive rate, so it enters FPR only (it calls everything bog).
  stopifnot(
    agg_thin$n_models_pos == 2, agg_thin$n_models_neg == 3,
    abs(agg_thin$recall_bog - agg$recall_bog) < 1e-12,
    abs(agg_thin$fpr_bog - mean(c(per_model$fpr_bog, 1))) < 1e-12
  )

  invisible(list(pooled_auc = pooled_auc, per_model = per_model, aggregate = agg))
}

if (sys.nframe() == 0L) {
  source("R/config.R")
  source("R/functions.R")
  res <- check_skill_aggregation()
  cat(sprintf(
    "check_skill_aggregation: pass (pooled AUC %.2f; per-model aggregate AUC %.2f)\n",
    res$pooled_auc, res$aggregate$auc_bog
  ))
}
