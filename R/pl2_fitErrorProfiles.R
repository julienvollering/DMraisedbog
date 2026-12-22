# Held-out skill along the temperature gradient ####

# PURPOSE: Turns the cross-validation into skill per forest along the bio10 gradient, compares the axes skill could follow (bio10, offset, DI), and sets the area-of-applicability threshold the map is masked with.

# REPORTED IN: Methods, "Skill along the temperature gradient" and "Area of applicability";
# Results, "Skill along the temperature gradient"; fig-skill; S5 Table; S3 Fig; S1 Text,
# *Dissimilarity index* (the threshold). History: plan_skillRevision.md. Until 2026-12-22 this
# script also profiled skill in bins of the offset and of DI; nothing reported them (git has it).

# pl2_evaluate.R reports how well the model does on average; this asks how that skill changes
# along the climate gradient the projection moves the bogs up, so a reader can look up a
# bog's bio10 under a scenario and see how forests like the production one did there. The
# patterns are not strong enough to present geographically: no skill value is written to the
# map, which carries offset, DI and the area of applicability.
#
# SKILL IS COMPUTED WITHIN ONE MODEL, THEN AVERAGED. A metric over rows pooled from several
# forests describes the mixture, not a forest, and can show skill none of them has (notebook
# 2026-12-21). Every metric here goes through skill_by_model() and aggregate_skill()
# (R/functions.R): per model first, then the equal-weight mean over the models that hold
# enough rows, with the range between them. tools/check_skill_aggregation.R (audit check I24)
# is the regression test; audit check I25 re-derives the bins independently.
#
# WHICH FORESTS. The predictions file holds four arms (pl2_evaluate.R), never pooled.
# fig-skill draws two sets, because its bins are read against the production model:
#  - truncation: forests trained on every row colder than a cutoff inside the warm partition,
#    scored above it. They have seen most of the gradient, as the production model has;
#  - the LOPO folds holding out an interior partition: the only forests whose held-out rows
#    lie inside their own training range.
# The cumulative arm is given in the same bins as a sensitivity (S5 Table).
#
# WHY bio10 AND NOT DISTANCE FROM THE TRAINING DATA. The forests' false-positive rates line up
# better on where a row sits on the gradient than on how far it is from the training data
# (axis comparison below, S3 Fig). The offset is still computed, for that comparison and for
# the map's offset layer:
#
#   offset = row bio10 - bio10 of the warmest raised bog in that model's TRAINING set
#
# The production reference (the warmest of all training bogs) is saved here and reused by
# pl2_mapReliability.R, so cross-validation and map offsets share an origin.
#
# WHAT IS MEASURED. Raised-bog AUC, recall and false-positive rate at the argmax. The forest's
# score is not a probability of presence (case.wt / make.size reweight the prior).

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(mgcv)

source("R/functions.R")
source("R/config.R")

## Configuration ####

# fig-skill: the warm-truncation arm, and the LOPO folds that hold out an interior partition.
CV_ARM <- "truncation"
INSIDE_ARM <- "lopo"
# In the same bins as a sensitivity, S5 Table.
SENSITIVITY_ARM <- "cumulative"
# The area-of-applicability fence is over all five leave-one-out folds.
AOA_ARM <- "lopo"
# All four arms enter the axis comparison.
ARMS <- c("truncation", "lopo", "cumulative", "pairwise")

AXIS_FEATURE <- PARTITION_AXIS
# The offset is measured from the warmest training bog (the edge of the bogs' range).
OFFSET_REF <- "edge"

# Bins along absolute bio10: 0.25 C, per forest, then the plain mean over the forests in the
# bin. A forest-bin's false-positive rate needs MIN_NEG absence rows. Its recall is kept from
# THIN_MIN held-out raised bogs up; a bin where no forest holds MIN_POS is flagged thin: above
# ~16.75 C none does, and the figure shows these values as thin rather than hiding that recall
# recovers there.
BIO10_BIN <- 0.25
MIN_POS <- 30
MIN_NEG <- 30
THIN_MIN <- 5

record_settings(
  "R/pl2_fitErrorProfiles.R",
  cv_arm = CV_ARM,
  inside_arm = INSIDE_ARM,
  sensitivity_arm = SENSITIVITY_ARM,
  axis_feature = AXIS_FEATURE,
  offset_ref = OFFSET_REF,
  min_pos = MIN_POS,
  min_neg = MIN_NEG,
  bio10_bin = BIO10_BIN,
  thin_min = THIN_MIN,
  skill_unit = "model (training set); equal-weight mean over models",
  uncertainty = "range over models",
  aoa_rule = "Tukey upper fence of held-out DI (all leave-one-partition-out folds)"
)

## Inputs ####

assert_fresher(
  "output/pl2/predictions_cv_topfeature.csv",
  "output/pl2/modeling_frame_regional_partitioned_topfeature.csv"
)
assert_fresher(
  "output/pl2/predictions_cv_topfeature.csv",
  "output/pl2/di_ruler_production.rds"
)
assert_fresher(
  "output/pl2/di_ruler_production.rds",
  "output/pl2/weights_feature_data_partitioning.csv"
)

preds <- read_csv(
  "output/pl2/predictions_cv_topfeature.csv",
  show_col_types = FALSE
) |>
  filter(arm %in% ARMS) |>
  mutate(
    response = factor(response, levels = RESPONSE_LEVELS),
    pred_class = factor(pred_class, levels = RESPONSE_LEVELS),
    # The model is the training set: one forest per (arm, train_partition) in every arm.
    model = paste(arm, train_partition, sep = ":")
  )
stopifnot(setequal(unique(preds$arm), ARMS))

ruler <- readRDS("output/pl2/di_ruler_production.rds")

# The axis feature is not carried in the predictions file; it comes back from the
# partitioned frame on the full row key, and the row count must not move.
frame <- read_csv(
  "output/pl2/modeling_frame_regional_partitioned_topfeature.csv",
  col_select = all_of(c("scenario", "response", "dataset", "x", "y", "partition", AXIS_FEATURE)),
  show_col_types = FALSE
) |>
  filter(scenario == "current") |>
  select(-scenario)

n_before <- nrow(preds)
preds <- preds |>
  left_join(frame, by = c("x", "y", "dataset", "response"))
stopifnot(nrow(preds) == n_before, !anyNA(preds[[AXIS_FEATURE]]))

## Signed offset from each model's training bogs ####

bog_axis <- frame |>
  filter(response == "bog") |>
  select(partition, value = all_of(AXIS_FEATURE))
all_partitions <- sort(unique(bog_axis$partition))

# The bio10 of the raised bogs a model trained on, from its label: "3" (pairwise),
# "all-but-3" (lopo), "1..3" (cumulative), "below-16.25" (truncation: every row with bio10
# below the threshold).
train_bog_values <- function(label) {
  if (grepl("^below-", label)) {
    return(bog_axis$value[bog_axis$value < as.numeric(sub("^below-", "", label))])
  }
  parts <- if (grepl("^all-but-", label)) {
    setdiff(all_partitions, as.integer(sub("^all-but-", "", label)))
  } else if (grepl("\\.\\.", label)) {
    ends <- as.integer(strsplit(label, "..", fixed = TRUE)[[1]])
    seq(ends[1], ends[2])
  } else {
    as.integer(label)
  }
  bog_axis$value[bog_axis$partition %in% parts]
}

model_ref <- preds |>
  distinct(arm, model, train_partition) |>
  mutate(
    train_bogs = map(train_partition, train_bog_values),
    ref_edge = map_dbl(train_bogs, max),
    n_train_bog = map_int(train_bogs, length)
  ) |>
  select(-train_bogs)
stopifnot(all(model_ref$n_train_bog > 0))

# The production reference: the warmest of ALL training bogs.
axis_ref_production <- max(bog_axis$value)

preds <- preds |>
  left_join(model_ref |> select(model, ref_edge), by = "model") |>
  mutate(offset_edge = .data[[AXIS_FEATURE]] - ref_edge)

cat("Production reference (", AXIS_FEATURE, "of the warmest training bog):",
    round(axis_ref_production, 3), "\n\n")
cat("Per-model references:\n")
model_ref |>
  arrange(arm, train_partition) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 4)

## Area-of-applicability threshold ####

# Stays on DI (a multivariate question), from HELD-OUT rows: each row's DI is its distance
# to the training set of the model that scored it, the quantity a prediction cell has.
# Pooling rows is legitimate here because DI is per row, not a skill metric; but the arm
# changes the distribution. The fence is over all five leave-one-partition-out folds:
# the standard design for this threshold, and every training row is held out exactly once.
# NOT REPORTED: the other arms' fences, printed to show how much the choice of arm matters.
tukey_fence <- function(x) {
  q <- quantile(x, c(0.25, 0.75))
  unname(q[2] + 1.5 * (q[2] - q[1]))
}
aoa_by_arm <- preds |>
  group_by(arm) |>
  summarise(aoa_threshold = tukey_fence(DI), .groups = "drop")
aoa_threshold <- aoa_by_arm$aoa_threshold[aoa_by_arm$arm == AOA_ARM]
stopifnot(length(aoa_threshold) == 1)

cat("\nAOA threshold (Tukey fence of held-out DI) by arm:\n")
print(as.data.frame(aoa_by_arm), row.names = FALSE, digits = 4)
cat("  read by the map:", round(aoa_threshold, 4), "\n\n")

## Skill along bio10: per-forest bin means ####

# The LOPO models whose held-out partition is interior: their held-out rows lie inside their
# training range. Every one of their rows must, or the set is mislabelled.
interior <- setdiff(all_partitions, range(all_partitions))
inside_models <- paste0(INSIDE_ARM, ":all-but-", interior)
stopifnot(
  all(inside_models %in% preds$model),
  all(preds$offset_edge[preds$model %in% inside_models] <= 0)
)

# The forests fig-skill draws, and the sensitivity arm for S5 Table. Skill per forest within
# the bin, then the plain mean over the forests that hold enough rows there (THIN_MIN raised
# bogs for recall, MIN_NEG others for FPR, both for AUC), with their range. `bin_thin` marks
# bins where no forest reaches MIN_POS.
bio10_sets <- list(
  main = c(unique(preds$model[preds$arm == CV_ARM]), inside_models),
  cumulative = unique(preds$model[preds$arm == SENSITIVITY_ARM])
)
BIO10_METRICS <- c("recall_bog", "fpr_bog", "auc_bog")

# NOT REPORTED (JV, 2026-12-21: written out until found necessary): the false-positive rate
# split by absence class and by data block, per forest and bin, in
# error_profiles_bio10_by_forest.csv only.
fpr_split <- function(d) {
  d |>
    filter(response != "bog") |>
    group_by(model, abin) |>
    summarise(
      fpr_bog_nonpeat = mean(pred_class[response == "nonpeat"] == "bog"),
      fpr_bog_otherpeat = mean(pred_class[response == "otherpeat"] == "bog"),
      fpr_bog_NO = mean(pred_class[dataset == "NO"] == "bog"),
      fpr_bog_EU = mean(pred_class[dataset == "EU"] == "bog"),
      .groups = "drop"
    ) |>
    mutate(across(starts_with("fpr_bog_"), ~ ifelse(is.nan(.x), NA_real_, .x)))
}

bio10_by_forest <- imap_dfr(bio10_sets, function(models, set) {
  d <- preds |>
    filter(model %in% models) |>
    mutate(abin = floor(.data[[AXIS_FEATURE]] / BIO10_BIN))
  skill_by_model(d, model = "model", by = "abin") |>
    left_join(
      d |>
        group_by(model, abin) |>
        summarise(bio10_median = median(.data[[AXIS_FEATURE]]), .groups = "drop"),
      by = c("model", "abin")
    ) |>
    left_join(fpr_split(d), by = c("model", "abin")) |>
    transmute(
      forests = set, model, abin,
      bin_lo = abin * BIO10_BIN, bin_hi = bin_lo + BIO10_BIN, bio10_median,
      n_pos, n_neg, recall_bog, fpr_bog, auc_bog,
      recall_thin = n_pos < MIN_POS,
      fpr_bog_nonpeat, fpr_bog_otherpeat, fpr_bog_NO, fpr_bog_EU
    )
})
bio10_bins <- bio10_by_forest |>
  group_by(forests) |>
  group_modify(~ aggregate_skill(.x, by = c("abin", "bin_lo", "bin_hi"), min_pos = THIN_MIN,
                                 min_neg = MIN_NEG, metrics = BIO10_METRICS)) |>
  ungroup() |>
  # n_pos and n_neg of aggregate_skill() sum over forests, which here score the same rows
  # repeatedly; the bogs behind a bin are the largest count any one forest holds.
  select(-n_pos, -n_neg, -n_models_excluded) |>
  left_join(
    bio10_by_forest |>
      group_by(forests, abin) |>
      summarise(
        bio10 = mean(bio10_median),
        n_pos_max = max(n_pos),
        n_neg_max = max(n_neg),
        bin_thin = max(n_pos) < MIN_POS,
        .groups = "drop"
      ),
    by = c("forests", "abin")
  )
# Forest-bins too small for a metric carry no value for it (as in the aggregate).
bio10_by_forest <- bio10_by_forest |>
  mutate(
    recall_bog = ifelse(n_pos >= THIN_MIN, recall_bog, NA_real_),
    fpr_bog = ifelse(n_neg >= MIN_NEG, fpr_bog, NA_real_),
    auc_bog = ifelse(n_pos >= THIN_MIN & n_neg >= MIN_NEG, auc_bog, NA_real_)
  )

cat("\n== fig-skill: mean over forests per", BIO10_BIN, "C bin of bio10 ==\n")
bio10_bins |>
  filter(forests == "main") |>
  select(bin_lo, n_models_pos, n_models_neg, n_pos_max, n_neg_max, bin_thin, recall_bog,
         recall_bog_min, recall_bog_max, fpr_bog, fpr_bog_min, fpr_bog_max, auc_bog) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 2)

## Which axis does skill follow? Absolute bio10, offset, DI ####

# For each metric, the same smooth is fitted to every forest's held-out rows along one of
# three candidate axes: the row's absolute bio10, its offset beyond the forest's warmest
# training raised bog, and its DI to the forest's training set. A forest random effect is in
# every fit, so skill is still per model (the population smooth is the across-forest
# aggregate), and the fits differ only in which axis the forests' curves are aligned on. If
# skill followed similarity to the training data, offset or DI would fit best.
# Per row, binomial: recall over held-out raised bogs (called raised bog or not), FPR over
# the other rows. Three row sets: the forests of fig-skill (truncation + interior LOPO);
# every forest, rows warmer than the forest's warmest training bog only (the side the
# projection extrapolates to); every forest, every row. S3 Fig reports the deviance explained
# for FPR on all three.
# NOT REPORTED: the same comparison for recall, and the AICs. Recall cannot tell the axes apart
# for the forests of fig-skill (its rows sit in two clusters on bio10); over all forests and
# rows it favoured DI on 2026-12-22, so S3 Fig's statement holds for false positives only.
AXIS_CANDIDATES <- c(bio10 = AXIS_FEATURE, offset = "offset_edge", DI = "DI")
GAM_K <- 10
gam_rows <- preds |>
  mutate(
    model = factor(model),
    called = pred_class == "bog",
    bio10 = .data[[AXIS_FEATURE]]
  )
forest_sets <- list(
  main = bio10_sets$main,
  warm_side = unique(preds$model),
  all = unique(preds$model)
)
row_filter <- list(main = quote(TRUE), warm_side = quote(offset_edge > 0), all = quote(TRUE))
metric_rows <- list(recall = quote(response == "bog"), fpr = quote(response != "bog"))

fit_axis <- function(d, axis) {
  f <- as.formula(sprintf("called ~ s(%s, k = %d) + s(model, bs = 're')", axis, GAM_K))
  bam(f, family = binomial, data = d, method = "fREML", discrete = TRUE)
}
axis_comparison <- list()
for (set in names(forest_sets)) {
  for (m in names(metric_rows)) {
    d <- gam_rows |>
      filter(model %in% forest_sets[[set]], !!metric_rows[[m]], !!row_filter[[set]]) |>
      droplevels()
    for (a in names(AXIS_CANDIDATES)) {
      fit <- fit_axis(d, unname(AXIS_CANDIDATES[a]))
      axis_comparison[[length(axis_comparison) + 1]] <- tibble(
        forests = set, metric = m, axis = a, n_rows = nrow(d), n_forests = nlevels(d$model),
        aic = AIC(fit), dev_expl = summary(fit)$dev.expl
      )
    }
  }
}
axis_comparison <- bind_rows(axis_comparison) |>
  group_by(forests, metric) |>
  mutate(delta_aic = aic - min(aic)) |>
  ungroup()
cat("\n== Axis comparison (lower AIC = the axis the forests' curves align on) ==\n")
print(as.data.frame(axis_comparison), row.names = FALSE, digits = 4)

# The GAMs serve this comparison only and are not drawn as curves: a common smooth plus a
# forest intercept assumes every forest's curve has the same shape, and they do not (above
# 20 C the forest trained below 15.95 C calls most absences raised bog, the others almost
# none).

# Per-forest binned FPR along each axis, for S3 Fig (0.25 C for bio10 and offset, 0.1 for DI;
# a forest-bin is kept with >= MIN_NEG absence rows).
AXIS_BIN_WIDTH <- c(bio10 = BIO10_BIN, offset = BIO10_BIN, DI = 0.1)
axis_bins <- map_dfr(names(AXIS_CANDIDATES), function(a) {
  col <- unname(AXIS_CANDIDATES[a])
  gam_rows |>
    filter(model %in% forest_sets$main, response != "bog") |>
    mutate(axis = a, value = .data[[col]], abin = floor(value / AXIS_BIN_WIDTH[[a]])) |>
    group_by(axis, model, abin) |>
    summarise(value = median(value), n_neg = n(), fpr_bog = mean(called), .groups = "drop") |>
    filter(n_neg >= MIN_NEG)
}) |>
  left_join(model_ref |> select(model, ref_edge), by = "model")

## Save ####

error_profiles <- list(
  bio10_bins = bio10_bins,
  bio10_by_forest = bio10_by_forest,
  axis_comparison = axis_comparison,
  axis_bins = axis_bins,
  inside_models = inside_models,
  axis = "offset",
  axis_feature = AXIS_FEATURE,
  offset_ref = OFFSET_REF,
  axis_ref_production = axis_ref_production,
  # NOT REPORTED: each forest's own reference and number of training bogs, for reading by hand.
  model_ref = model_ref,
  aoa_threshold = aoa_threshold,
  aoa_arm = AOA_ARM,
  cv_arm = CV_ARM,
  min_pos = MIN_POS,
  min_neg = MIN_NEG,
  thin_min = THIN_MIN,
  bio10_bin = BIO10_BIN,
  ruler_train_avg_dist = ruler$train_avg_dist
)

saveRDS(error_profiles, "output/pl2/error_profiles.rds")
# The bins also as text: audit check I25 and RUNALL's run-to-run diff read them.
write_csv(bio10_bins, "output/pl2/error_profiles_bio10_bins.csv", append = FALSE)
write_csv(bio10_by_forest, "output/pl2/error_profiles_bio10_by_forest.csv", append = FALSE)
write_csv(axis_comparison, "output/pl2/error_profiles_axis_comparison.csv", append = FALSE)

cat("\nWrote output/pl2/error_profiles.rds (+ three CSVs)\n")

# sessionInfo ####

sessioninfo::session_info()
