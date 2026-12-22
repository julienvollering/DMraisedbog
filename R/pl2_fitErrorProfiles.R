# Fit skill-versus-novelty error profiles ####

# PURPOSE: Turns the cross-validation into reliability curves -- skill per model as a function of signed bio10 offset from that model's training bogs, averaged over models with each model's value kept -- plus the area-of-applicability threshold the map is masked with.

# The step that converts a verdict into a calibration. pl2_evaluate.R reports how well the
# model does on average; this asks how that skill DECAYS as a prediction moves away from the
# climate the training bogs occupy, so a number can be attached to each future pixel rather
# than one accuracy quoted for the whole map.
#
# SKILL IS COMPUTED WITHIN ONE MODEL, THEN AVERAGED (plan_skillRevision.md; notebook
# 2026-12-21). Until 2026-12-21 each offset bin's skill was computed over the held-out rows
# of all the forests that scored the bin, pooled. A metric over pooled rows describes the
# MIXTURE of forests, not a forest: in the warm bin the coldest-trained forest called nearly
# everything raised bog and supplied 73% of the bin's raised-bog rows but 37% of its
# absences, the others called nearly nothing, and the pooled bin showed recall 0.57 against
# FPR 0.36 and AUC 0.69 where the forests averaged 0.20, 0.26 and 0.51. So every metric here
# goes through skill_by_model() (R/functions.R), which groups by model before computing
# anything, and aggregate_skill(), which takes the equal-weight mean over the models that
# hold enough rows of both classes in the bin. tools/check_skill_aggregation.R (audit check
# I24) is the regression test.
#
# WHICH ARMS CALIBRATE (plan_skillRevision.md section 7). The predictions file holds four
# arms (pl2_evaluate.R), each profiled separately, never pooled. The map reads two regimes:
#  - beyond the warmest training bog, truncation (CV_ARM): forests trained on every row
#    below a bio10 threshold inside the warm partition (15.95-17.0 C) and scored above it.
#    They have seen most of the gradient, as the production model has, and are asked to
#    extend about as far as the projection does (E7).
#  - inside the range, the LOPO folds holding out an interior partition (INSIDE_ARM): the
#    only forests whose held-out rows lie inside their own training range (E6). One value.
#  - cumulative (sensitivity): forests trained on partitions 1..k and scored on k+1..5, and
#    the mirror on the cold side. Same family as truncation with the thresholds at the
#    partition boundaries; its low thresholds give forests that saw only the coldest bogs
#    and over-call raised bog when asked to extend 2-3 C (the first design, superseded).
#  - pairwise (sensitivity): one forest per partition. Partitions 2-4 are only 0.3-0.5 C
#    wide on bio10, so these forests cannot learn the response the projection extrapolates
#    along, and the stage-1 table of the plan showed them so unlike each other that an
#    interval over them mostly measured which forest was asked.
#  - lopo (reference for production skill): k-1 partitions per forest. Its bins are scored
#    by one or two forests, since bins and folds were both cut on bio10.
#
# WHY THE AXIS IS SIGNED bio10 OFFSET AND NOT DI (notebook 2026-09-12). DI was the axis
# until it was measured properly, and then it failed in two ways at once: no resolution
# where the map is (every projected cell read one bin), and it mixes opposite cases (an
# oddly COLD cell and an oddly WARM one score alike on an unsigned scalar, and this model
# treats them oppositely). Signed offset is one-dimensional, SIGNED and bog-referenced:
#
#   offset = row bio10 - reference bio10 of the BOG rows in that model's TRAINING set
#
# with two references computed (plan D4; JV decides on the plots):
#   median: the median training bog ("+2 C warmer than the typical bog it learned from");
#   edge:   the warmest training bog ("+2 C beyond anything it learned a bog at"). Under the
#           median reference +2 C means different things for a narrow-band and a full-range
#           model; under the edge reference it does not.
# OFFSET_REF is the one the map reads: EDGE (JV, 2026-12-21). Each model is measured against what it saw, and the
# production reference (the same statistic over all training bogs) is saved here and reused
# by pl2_mapReliability.R, so CV and map offsets share an origin.
#
# DI IS STILL COMPUTED AND STILL PROFILED (`profiles_di`): the area-of-applicability
# threshold is a multivariate question and stays on DI.
#
# WHAT IS MEASURED (notebook 2026-08-17). Raised-bog AUC, recall and false-positive rate at
# the argmax operating point (decided 2026-12-21, ms/shorten/ledger_cvarms.md), plus the
# macro summaries. P-hat is not a probability of presence (case.wt / make.size reweight the
# prior), and these are class-conditional likelihoods, not posteriors.
#
# BINS ARE FIXED IN DEGREES, CHOSEN BEFORE LOOKING (plan D5). The old bins were equal-count
# quantiles of the pooled bog rows: equal in rows, not in models. Now 1 C bins (BIN_EDGES),
# and a model enters a bin only with at least MIN_POS raised-bog and MIN_NEG other rows in
# it; bins no model enters say so (n_models = 0) instead of borrowing a neighbour.
#
# UNCERTAINTY IS THE SPREAD BETWEEN MODELS (plan D6). With 4-8 models per arm a bootstrap
# over them is coarse; instead each model's value is written out (error_profiles_by_model.csv)
# and drawn, and the aggregate carries the range over the models that entered
# (`<metric>_min`, `<metric>_max`).

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(mgcv)

source("R/functions.R")
source("R/config.R")

## Configuration ####

# Beyond the warmest training bog the map reads the warm-truncation arm; inside the range it
# reads the LOPO folds that hold out an interior partition (plan_skillRevision.md E6, E7).
CV_ARM <- "truncation"
INSIDE_ARM <- "lopo"
SENSITIVITY_ARMS <- c("cumulative", "pairwise", "lopo")
COMPARE_ARM <- "lopo"
ARMS <- c(CV_ARM, SENSITIVITY_ARMS)

PROFILE_AXIS <- "offset"
AXIS_FEATURE <- PARTITION_AXIS

# Both references are profiled; OFFSET_REF is the one written as `profiles` and read by the
# map. D4, decided by JV 2026-12-21 on reliability_curves_by_ref.png: the warmest training
# bog (edge).
OFFSET_REFS <- c("median", "edge")
OFFSET_REF <- "edge"

# The map reads the curve only BEYOND the warmest training bog (offset > MAP_OFFSET_MIN);
# inside the range it reads the interior LOPO value (below). In the pairwise, cumulative and
# truncation arms no held-out row is inside its model's bio10 range, because the training and
# held-out sets do not overlap on bio10: warm-side models are scored only on rows warmer than
# their warmest bog (edge offset >= 0), cold-side cumulative models only on rows colder than
# partition 4's warmest bog while their own warmest bog is partition 5's 18.05 C (edge offset
# <= -2.1). Their negative edge offsets are COLD extrapolation, while on the map a negative
# offset means inside the production model's range: not the same situation, so those bins
# are never read by the map. The LOPO forests holding out an interior partition are the
# exception: their held-out rows lie inside their range (notebook 2026-12-21).
MAP_OFFSET_MIN <- 0

# Fixed bins, open at both ends (plan D5, E10): 0.5 C from the warmest training bog to +2,
# where the truncation arm's held-out raised bogs end, then 2-3 and beyond; coarser below 0,
# where only the sensitivity arms have rows.
BIN_EDGES <- c(-Inf, -3, -2, -1, 0, 0.5, 1, 1.5, 2, 3, Inf)

# A model enters a bin's aggregate only with this many raised-bog and other rows in it.
MIN_POS <- 30
MIN_NEG <- 30

# The DI curve keeps bog-count quantile edges (on the calibrating arm), as a location
# choice only: its metrics are per model like everything else.
N_DI_BINS <- 8

# Run-time composition check (plan section 4.3): warn when, within a bin, one model's
# share of the raised-bog rows and its share of the absence rows differ by more than this.
# That gap is what lets pooled rows show skill no model has.
COMPOSITION_WARN <- 0.20

record_settings(
  "R/pl2_fitErrorProfiles.R",
  cv_arm = CV_ARM,
  sensitivity_arms = SENSITIVITY_ARMS,
  compare_arm = COMPARE_ARM,
  profile_axis = PROFILE_AXIS,
  axis_feature = AXIS_FEATURE,
  offset_ref = OFFSET_REF,
  map_offset_min = MAP_OFFSET_MIN,
  bin_edges = BIN_EDGES,
  min_pos = MIN_POS,
  min_neg = MIN_NEG,
  n_di_bins = N_DI_BINS,
  composition_warn = COMPOSITION_WARN,
  skill_unit = "model (training set); equal-weight mean over models",
  uncertainty = "range over models",
  aoa_rule = "Tukey upper fence of held-out DI (calibrating arm)"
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

ref_stat <- list(median = median, edge = max)

model_ref <- preds |>
  distinct(arm, model, train_partition) |>
  mutate(
    train_bogs = map(train_partition, train_bog_values),
    ref_median = map_dbl(train_bogs, median),
    ref_edge = map_dbl(train_bogs, max),
    n_train_bog = map_int(train_bogs, length)
  ) |>
  select(-train_bogs)
stopifnot(all(is.finite(model_ref$ref_median)), all(model_ref$n_train_bog > 0))

# The production references: the same statistics over ALL training bogs.
axis_ref_production_all <- map_dbl(ref_stat, ~ .x(bog_axis$value))
axis_ref_production <- axis_ref_production_all[[OFFSET_REF]]

preds <- preds |>
  left_join(model_ref |> select(model, ref_median, ref_edge), by = "model") |>
  mutate(
    offset_median = .data[[AXIS_FEATURE]] - ref_median,
    offset_edge = .data[[AXIS_FEATURE]] - ref_edge
  )

cat("Arms:", paste(ARMS, collapse = ", "), "| calibrating:", CV_ARM,
    "| offset reference read by the map:", OFFSET_REF, "\n")
cat("Production references (", AXIS_FEATURE, "): median", round(axis_ref_production_all[["median"]], 3),
    "| edge", round(axis_ref_production_all[["edge"]], 3), "\n\n")
cat("Per-model references:\n")
model_ref |>
  arrange(arm, train_partition) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 4)

## Area-of-applicability threshold ####

# Stays on DI (a multivariate question), from HELD-OUT rows of the calibrating arm: each
# row's DI is its distance to the training set of the model that scored it, the quantity a
# prediction cell has. Pooling rows is legitimate here because DI is per row, not a skill
# metric; but the arm changes the distribution, so the pairwise fence (the threshold before
# 2026-12-21) is reported alongside (plan D9).
tukey_fence <- function(x) {
  q <- quantile(x, c(0.25, 0.75))
  unname(q[2] + 1.5 * (q[2] - q[1]))
}
# The LOPO models whose held-out partition is interior: their held-out rows lie inside their
# training range (E6). Needed here for the AOA fence and below for the inside regime.
interior <- setdiff(all_partitions, range(all_partitions))
inside_models <- paste0(INSIDE_ARM, ":all-but-", interior)
stopifnot(all(inside_models %in% preds$model))

# The fence the map uses is over the rows the map is calibrated on: the calibrating arm and
# the interior LOPO folds (E11). Every arm's own fence is reported alongside.
aoa_by_arm <- bind_rows(
  preds |> group_by(arm) |> summarise(aoa_threshold = tukey_fence(DI), .groups = "drop"),
  tibble(
    arm = "map (calibrating arm + interior LOPO folds)",
    aoa_threshold = tukey_fence(preds$DI[preds$arm == CV_ARM | preds$model %in% inside_models])
  )
)
aoa_threshold <- aoa_by_arm$aoa_threshold[nrow(aoa_by_arm)]

cat("\nAOA threshold (Tukey fence of held-out DI) by arm:\n")
print(as.data.frame(aoa_by_arm), row.names = FALSE, digits = 4)
cat("  read by the map:", round(aoa_threshold, 4), "\n\n")

## Per-model skill along an axis ####

# Extra per model-bin, beyond skill_by_model(): where the rows sit on the axis, and the
# false-positive rate split by absence class and by block (plan D7: written out for later,
# not reported in the text).
model_bin_extras <- function(d, axis_col) {
  d |>
    group_by(model, bin) |>
    summarise(
      axis_median = median(.data[[axis_col]]),
      DI_median = median(DI),
      n_nonpeat = sum(response == "nonpeat"),
      n_otherpeat = sum(response == "otherpeat"),
      fpr_bog_nonpeat = mean(pred_class[response == "nonpeat"] == "bog"),
      fpr_bog_otherpeat = mean(pred_class[response == "otherpeat"] == "bog"),
      fpr_bog_NO = mean(pred_class[response != "bog" & dataset == "NO"] == "bog"),
      fpr_bog_EU = mean(pred_class[response != "bog" & dataset == "EU"] == "bog"),
      .groups = "drop"
    ) |>
    mutate(across(starts_with("fpr_bog_"), ~ ifelse(is.nan(.x), NA_real_, .x)))
}

AGG_METRICS <- c("auc_bog", "recall_bog", "fpr_bog", "macro_auc", "Gmean_macro",
                 "recall_nonpeat", "recall_otherpeat",
                 "fpr_bog_nonpeat", "fpr_bog_otherpeat", "fpr_bog_NO", "fpr_bog_EU")

profile_axis <- function(d, axis_col, edges) {
  d <- d |>
    mutate(bin = cut(.data[[axis_col]], breaks = edges, labels = FALSE,
                     include.lowest = TRUE, right = FALSE))
  stopifnot(!anyNA(d$bin))

  by_model <- skill_by_model(d, model = "model", by = "bin") |>
    left_join(model_bin_extras(d, axis_col), by = c("model", "bin")) |>
    mutate(
      # Entry per metric (E9): recall needs MIN_POS raised-bog rows, FPR MIN_NEG others,
      # AUC both. `enters` is the both-classes rule.
      enters = n_pos >= MIN_POS & n_neg >= MIN_NEG,
      enters_pos = n_pos >= MIN_POS,
      enters_neg = n_neg >= MIN_NEG,
      bin_lo = edges[bin],
      bin_hi = edges[bin + 1]
    )

  agg <- aggregate_skill(by_model, by = "bin", min_pos = MIN_POS, min_neg = MIN_NEG,
                         metrics = AGG_METRICS)

  # The bin's location: the median axis value over the rows of the models that entered it
  # (a location, not a metric, so rows may pool). Bins no model entered keep the median
  # over all their rows, for labelling.
  entered <- by_model |> filter(enters_pos | enters_neg) |> select(model, bin)
  loc <- bind_rows(
    d |> semi_join(entered, by = c("model", "bin")) |> mutate(set = "entered"),
    d |> mutate(set = "all")
  ) |>
    group_by(bin, set) |>
    summarise(axis_median = median(.data[[axis_col]]), n_rows = n(), .groups = "drop") |>
    pivot_wider(names_from = set, values_from = c(axis_median, n_rows))
  if (!"axis_median_entered" %in% names(loc)) loc$axis_median_entered <- NA_real_

  profiles <- tibble(bin = seq_len(length(edges) - 1)) |>
    mutate(bin_lo = edges[bin], bin_hi = edges[bin + 1]) |>
    left_join(loc, by = "bin") |>
    mutate(axis_median = coalesce(axis_median_entered, axis_median_all)) |>
    select(bin, bin_lo, bin_hi, axis_median, n_rows = n_rows_all) |>
    left_join(agg, by = "bin") |>
    mutate(across(c(n_models, n_models_pos, n_models_neg), ~ coalesce(.x, 0L))) |>
    filter(!is.na(n_rows))

  list(by_model = by_model, profiles = profiles, edges = edges)
}

# Composition per bin (plan section 4.3): each model's share of the bin's raised-bog rows
# and of its absence rows. Where they differ a lot, pooled metrics would mislead.
composition <- function(by_model) {
  by_model |>
    group_by(bin) |>
    mutate(
      share_pos = n_pos / sum(n_pos),
      share_neg = n_neg / sum(n_neg),
      share_gap = share_pos - share_neg
    ) |>
    ungroup() |>
    select(bin, bin_lo, bin_hi, model, n_pos, n_neg, share_pos, share_gap, share_neg, enters)
}

## Fit: every arm x offset reference ####

fits <- expand_grid(arm = ARMS, offset_ref = OFFSET_REFS) |>
  mutate(fit = map2(arm, offset_ref, function(a, r) {
    profile_axis(filter(preds, arm == a), paste0("offset_", r), BIN_EDGES)
  }))

by_model_all <- fits |>
  mutate(t = map(fit, "by_model")) |>
  select(arm, offset_ref, t) |>
  unnest(t)
profiles_all <- fits |>
  mutate(t = map(fit, "profiles")) |>
  select(arm, offset_ref, t) |>
  unnest(t)
composition_all <- fits |>
  mutate(t = map(fit, ~ composition(.x$by_model))) |>
  select(arm, offset_ref, t) |>
  unnest(t)

profiles <- profiles_all |> filter(arm == CV_ARM, offset_ref == OFFSET_REF) |> select(-arm, -offset_ref)
profiles_compare <- profiles_all |> filter(arm == COMPARE_ARM, offset_ref == OFFSET_REF) |> select(-arm, -offset_ref)
by_model <- by_model_all |> filter(arm == CV_ARM, offset_ref == OFFSET_REF) |> select(-arm, -offset_ref)

show_cols <- c("bin", "bin_lo", "bin_hi", "axis_median", "n_models", "n_models_excluded",
               "auc_bog", "recall_bog", "fpr_bog")
for (r in OFFSET_REFS) {
  for (a in ARMS) {
    cat("\n== Aggregate over models:", a, "arm,", r, "offset ==\n")
    profiles_all |>
      filter(arm == a, offset_ref == r) |>
      select(all_of(show_cols), recall_bog_min, recall_bog_max) |>
      as.data.frame() |>
      print(row.names = FALSE, digits = 3)
  }
}

cat("\n== Per model, calibrating arm (", CV_ARM, "),", OFFSET_REF, "offset ==\n")
by_model |>
  select(model, bin, bin_lo, n_pos, n_neg, enters, axis_median, auc_bog, recall_bog, fpr_bog) |>
  arrange(bin, model) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)

## Inside the training range: the interior LOPO folds ####

# A cell inside the production model's range (edge offset <= MAP_OFFSET_MIN) is read off
# the LOPO forests that hold out an interior partition (E6): the only CV forests whose
# held-out rows lie inside their own training range. One value for the regime, not a curve:
# the held-out rows span only edge offsets of about -3 to -2. Per model over all its
# held-out rows, then the mean over the models, with the range between them.
d_inside <- preds |> filter(model %in% inside_models)
inside_by_model <- skill_by_model(d_inside, model = "model") |>
  left_join(
    d_inside |>
      group_by(model) |>
      summarise(
        offset_edge_lo = min(offset_edge),
        offset_edge_median = median(offset_edge),
        offset_edge_hi = max(offset_edge),
        .groups = "drop"
      ),
    by = "model"
  )
inside <- aggregate_skill(inside_by_model, min_pos = MIN_POS, min_neg = MIN_NEG,
                          metrics = intersect(AGG_METRICS, names(inside_by_model))) |>
  mutate(
    offset_edge_lo = min(inside_by_model$offset_edge_lo),
    offset_edge_hi = max(inside_by_model$offset_edge_hi)
  )
# Every interior row must sit inside the range, or the regime is mislabelled.
stopifnot(all(d_inside$offset_edge <= MAP_OFFSET_MIN))

cat("\n== Inside the range (", paste(inside_models, collapse = ", "), ") ==\n")
inside_by_model |>
  select(model, n_pos, n_neg, offset_edge_median, auc_bog, recall_bog, fpr_bog) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)
inside |>
  select(n_models, auc_bog, auc_bog_min, auc_bog_max, recall_bog, recall_bog_min,
         recall_bog_max, fpr_bog, fpr_bog_min, fpr_bog_max) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)

## Which axis does skill follow? Absolute bio10, offset, DI (plan E21) ####

# For each metric, the same smooth is fitted to every forest's held-out rows along one of
# three candidate axes: the row's absolute bio10, its offset beyond the forest's warmest
# training raised bog, and its DI to the forest's training set. A forest random effect is in
# every fit, so skill is still per model (the population smooth is the across-forest
# aggregate), and the fits differ only in which axis the forests' curves are aligned on. If
# skill followed similarity to the training data, offset or DI would fit best.
# Per row, binomial: recall over held-out raised bogs (called raised bog or not), FPR over
# the other rows. Three row sets: the forests the map reads (truncation + interior LOPO);
# every forest, rows warmer than the forest's warmest training bog only (the side the
# projection extrapolates to); every forest, every row. On 2026-12-22 bio10 won the first
# two clearly; on all rows, narrow forests scored on both sides favoured DI for recall and
# offset (barely) for FPR, because offset is one-sided and cannot register distance below a
# forest's range (plan E21).
AXIS_CANDIDATES <- c(bio10 = AXIS_FEATURE, offset = "offset_edge", DI = "DI")
GAM_K <- 10
gam_rows <- preds |>
  mutate(
    model = factor(model),
    called = pred_class == "bog",
    bio10 = .data[[AXIS_FEATURE]]
  )
forest_sets <- list(
  map = c(unique(preds$model[preds$arm == CV_ARM]), inside_models),
  warm_side = unique(preds$model),
  all = unique(preds$model)
)
row_filter <- list(map = quote(TRUE), warm_side = quote(offset_edge > 0), all = quote(TRUE))
metric_rows <- list(recall = quote(response == "bog"), fpr = quote(response != "bog"))

fit_axis <- function(d, axis) {
  f <- as.formula(sprintf("called ~ s(%s, k = %d) + s(model, bs = 're')", axis, GAM_K))
  bam(f, family = binomial, data = d, method = "fREML", discrete = TRUE)
}
axis_comparison <- list()
axis_fits <- list()
for (set in names(forest_sets)) {
  for (m in names(metric_rows)) {
    d <- gam_rows |>
      filter(model %in% forest_sets[[set]], !!metric_rows[[m]], !!row_filter[[set]]) |>
      droplevels()
    for (a in names(AXIS_CANDIDATES)) {
      fit <- fit_axis(d, unname(AXIS_CANDIDATES[a]))
      if (set == "map") axis_fits[[m]][[a]] <- fit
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

# The curves the map reads, along absolute bio10. Skill per model, then aggregated: each
# forest's own fitted curve (its random effect included) over the bio10 span it was scored
# on, then at each bio10 the mean over the forests scored there, with their range. The
# population curve (random effect excluded) is not used: where only one group of forests
# has rows, their random effect absorbs the level and the curve falls outside every forest.
# Recall is drawn only as far as some forest has MIN_POS held-out raised bogs in a 0.25 C
# bin: beyond that the smooth bridges a span with no estimate (16.6-18.05 C on 2026-12-22,
# 55 raised bogs scattered over five forests) and would be invented.
map_rows <- gam_rows |> filter(model %in% forest_sets$map)
recall_curve_max <- map_rows |>
  filter(response == "bog") |>
  mutate(abin = floor(bio10 / 0.25)) |>
  count(model, abin) |>
  filter(n >= MIN_POS) |>
  summarise(hi = 0.25 * (max(abin) + 1)) |>
  pull(hi)
CURVE_STEP <- 0.05
forest_curves <- function(fit, metric, rows, hi) {
  span <- rows |> group_by(model) |> summarise(lo = min(bio10), hi = min(max(bio10), hi), .groups = "drop")
  grid <- span |>
    filter(hi > lo) |>
    rowwise() |>
    reframe(model = model, bio10 = seq(ceiling(lo / CURVE_STEP) * CURVE_STEP, hi, by = CURVE_STEP))
  nd <- grid
  names(nd)[names(nd) == "bio10"] <- AXIS_FEATURE
  nd$model <- factor(nd$model, levels = levels(fit$model$model))
  grid |> mutate(metric = metric, est = as.numeric(predict(fit, nd, type = "response")))
}
skill_curves_by_forest <- bind_rows(
  forest_curves(axis_fits$fpr$bio10, "fpr_bog", filter(map_rows, response != "bog"), Inf),
  forest_curves(axis_fits$recall$bio10, "recall_bog", filter(map_rows, response == "bog"), recall_curve_max)
)
skill_curves <- skill_curves_by_forest |>
  mutate(bio10 = round(bio10, 2)) |>
  group_by(metric, bio10) |>
  summarise(lo = min(est), hi = max(est), n_forests = n(), est = mean(est), .groups = "drop")
# Per-forest binned values along each axis, for the figure only (0.25 C for bio10 and
# offset, 0.1 for DI; a forest-bin is drawn with >= MIN_POS / MIN_NEG rows). Recall is also
# kept for bins with THIN_MIN to MIN_POS - 1 test raised bogs, flagged `recall_thin`: above
# ~16.75 C no forest-bin reaches MIN_POS, and Fig 4 shows these values as thin rather than
# hiding that recall recovers there.
THIN_MIN <- 5
AXIS_BIN_WIDTH <- c(bio10 = 0.25, offset = 0.25, DI = 0.1)
axis_bins <- map_dfr(names(AXIS_CANDIDATES), function(a) {
  col <- unname(AXIS_CANDIDATES[a])
  gam_rows |>
    filter(model %in% forest_sets$map) |>
    mutate(axis = a, value = .data[[col]], abin = floor(value / AXIS_BIN_WIDTH[[a]])) |>
    group_by(axis, model, abin) |>
    summarise(
      value = median(value),
      n_pos = sum(response == "bog"),
      n_neg = sum(response != "bog"),
      recall_bog = if (n_pos >= THIN_MIN) mean(called[response == "bog"]) else NA_real_,
      recall_thin = n_pos < MIN_POS,
      fpr_bog = if (n_neg >= MIN_NEG) mean(called[response != "bog"]) else NA_real_,
      .groups = "drop"
    )
}) |>
  left_join(model_ref |> select(model, ref_edge), by = "model")

## Composition check ####

comp_flag <- composition_all |>
  filter(abs(share_gap) > COMPOSITION_WARN)
cat("\nModel-bins whose share of raised-bog rows and of absence rows differ by more than",
    COMPOSITION_WARN, "(pooled rows would mislead here; skill above is per model):\n")
comp_flag |>
  arrange(arm, offset_ref, bin, desc(abs(share_gap))) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 2)
if (nrow(comp_flag) > 0) {
  warning(sprintf(
    "%d model-bins (of %d) have raised-bog and absence shares more than %.0f points apart; pooled metrics would be misleading there (computed per model, as they must be).",
    nrow(comp_flag), nrow(composition_all), 100 * COMPOSITION_WARN
  ))
}

## The pooled numbers, for the record ####

# What the pre-2026-12-21 method would report for the calibrating arm, side by side with the
# per-model aggregate. Computed here only to document the size of the correction; NOT
# written to any output another script reads. calculate_ovr_auc() is called without the
# `model` argument on purpose.
pooled_vs_model <- preds |>
  filter(arm == CV_ARM) |>
  mutate(bin = cut(.data[[paste0("offset_", OFFSET_REF)]], breaks = BIN_EDGES,
                   labels = FALSE, include.lowest = TRUE, right = FALSE)) |>
  group_by(bin) |>
  summarise(
    pooled_recall_bog = mean(pred_class[response == "bog"] == "bog"),
    pooled_fpr_bog = mean(pred_class[response != "bog"] == "bog"),
    pooled_auc_bog = calculate_ovr_auc(prob_bog, response == "bog"),
    .groups = "drop"
  ) |>
  left_join(profiles |> select(bin, n_models, recall_bog, fpr_bog, auc_bog), by = "bin")
cat("\nPooled (old method, not used) vs per-model aggregate,", CV_ARM, "arm:\n")
print(as.data.frame(pooled_vs_model), row.names = FALSE, digits = 3)

## DI profiles (retained comparison) ####

d_cv <- filter(preds, arm == CV_ARM)
di_edges <- unique(quantile(d_cv$DI[d_cv$response == "bog"], probs = seq(0, 1, length.out = N_DI_BINS + 1)))
di_edges[1] <- -Inf
di_edges[length(di_edges)] <- Inf
fit_di <- profile_axis(d_cv, "DI", di_edges)

cat("\nDI profiles (", CV_ARM, "arm, per model then averaged):\n")
fit_di$profiles |>
  select(bin, axis_median, n_models, auc_bog, recall_bog, fpr_bog) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)

## Separation (class-conditional score quantiles), per model-bin ####

# Kept per model: score distributions pooled over models mix scales the same way pooled
# metrics do.
separation <- d_cv |>
  mutate(bin = cut(.data[[paste0("offset_", OFFSET_REF)]], breaks = BIN_EDGES,
                   labels = FALSE, include.lowest = TRUE, right = FALSE)) |>
  group_by(model, bin, response) |>
  summarise(
    n = n(),
    q10 = quantile(prob_bog, 0.10),
    q25 = quantile(prob_bog, 0.25),
    median = median(prob_bog),
    q75 = quantile(prob_bog, 0.75),
    q90 = quantile(prob_bog, 0.90),
    .groups = "drop"
  )

## Save ####

error_profiles <- list(
  profiles = profiles,
  by_model = by_model,
  profiles_compare = profiles_compare,
  inside = inside,
  axis_comparison = axis_comparison,
  skill_curves = skill_curves,
  skill_curves_by_forest = skill_curves_by_forest,
  axis_bins = axis_bins,
  axis_forests = forest_sets,
  gam_k = GAM_K,
  inside_by_model = inside_by_model,
  inside_models = inside_models,
  profiles_all = profiles_all,
  by_model_all = by_model_all,
  composition = composition_all,
  separation = separation,
  breaks = BIN_EDGES,
  profiles_di = fit_di$profiles,
  by_model_di = fit_di$by_model,
  breaks_di = di_edges,
  axis = PROFILE_AXIS,
  axis_feature = AXIS_FEATURE,
  offset_ref = OFFSET_REF,
  map_offset_min = MAP_OFFSET_MIN,
  axis_ref_production = axis_ref_production,
  axis_ref_production_all = axis_ref_production_all,
  model_ref = model_ref,
  aoa_threshold = aoa_threshold,
  aoa_by_arm = aoa_by_arm,
  cv_arm = CV_ARM,
  compare_arm = COMPARE_ARM,
  min_pos = MIN_POS,
  min_neg = MIN_NEG,
  ruler_train_avg_dist = ruler$train_avg_dist,
  source = "pl2_fitErrorProfiles.R"
)

saveRDS(error_profiles, "output/pl2/error_profiles.rds")
write_csv(profiles, "output/pl2/error_profiles_by_bin.csv", append = FALSE)
write_csv(profiles_compare, "output/pl2/error_profiles_by_bin_compare.csv", append = FALSE)
write_csv(profiles_all, "output/pl2/error_profiles_by_bin_all.csv", append = FALSE)
write_csv(by_model_all, "output/pl2/error_profiles_by_model.csv", append = FALSE)
write_csv(composition_all, "output/pl2/error_profiles_composition.csv", append = FALSE)
write_csv(fit_di$profiles, "output/pl2/error_profiles_by_bin_di.csv", append = FALSE)
write_csv(axis_comparison, "output/pl2/error_profiles_axis_comparison.csv", append = FALSE)
write_csv(skill_curves, "output/pl2/error_profiles_bio10_curves.csv", append = FALSE)
write_csv(
  bind_rows(inside_by_model, inside |> mutate(model = "mean over models")),
  "output/pl2/error_profiles_inside.csv",
  append = FALSE
)

# The bootstrap-interval file of the pooled method is gone (plan D6). Removed rather than
# left behind, so nothing downstream reads a stale interval.
if (file.exists("output/pl2/error_profiles_ci.csv")) {
  file.remove("output/pl2/error_profiles_ci.csv")
}

cat("\nWrote output/pl2/error_profiles.rds (+ nine CSVs)\n")

## Figures ####

metric_lab <- c(auc_bog = "AUC, raised bog vs rest", recall_bog = "recall (raised bog)",
                fpr_bog = "false-positive rate (raised bog)")
arm_col <- c(truncation = "#8c2d04", cumulative = "#1b4f9c", pairwise = "#d95f02", lopo = "grey35")

curve_long <- function(p) {
  p |>
    select(any_of(c("arm", "offset_ref")), bin, axis_median, n_models, all_of(names(metric_lab))) |>
    pivot_longer(all_of(names(metric_lab)), names_to = "metric", values_to = "value") |>
    mutate(metric = factor(metric_lab[metric], levels = metric_lab))
}
points_long <- function(bm) {
  bm |>
    filter(enters) |>
    select(any_of(c("arm", "offset_ref")), model, bin, axis_median, all_of(names(metric_lab))) |>
    pivot_longer(all_of(names(metric_lab)), names_to = "metric", values_to = "value") |>
    mutate(metric = factor(metric_lab[metric], levels = metric_lab))
}

# The D4 figure: both references side by side, every arm's aggregate as a line, the
# calibrating arm's models as points.
p_ref <- ggplot() +
  geom_hline(yintercept = 0.5, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(
    data = points_long(filter(by_model_all, arm == CV_ARM)),
    aes(axis_median, value), colour = arm_col[[CV_ARM]], alpha = 0.45, size = 1.2
  ) +
  # Lines broken at 0: on the edge axis no row falls between -2.1 and 0 (see MAP_OFFSET_MIN),
  # and a line across that gap would invent values.
  geom_line(
    data = curve_long(filter(profiles_all, n_models > 0)) |>
      mutate(side = axis_median >= 0),
    aes(axis_median, value, colour = arm, linetype = arm, group = interaction(arm, side)),
    linewidth = 0.7
  ) +
  scale_colour_manual(values = arm_col) +
  scale_linetype_manual(values = c(truncation = 1, cumulative = 5, pairwise = 2, lopo = 4)) +
  facet_grid(metric ~ offset_ref, labeller = labeller(
    offset_ref = c(median = "offset from the median training bog",
                   edge = "offset from the warmest training bog")
  )) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    title = "Skill per model against warming, two offset references",
    subtitle = sprintf("Lines: equal-weight mean over models (>= %d raised-bog and %d other rows per bin). Points: each %s model.",
                       MIN_POS, MIN_NEG, CV_ARM),
    x = sprintf("%s offset (C)", AXIS_FEATURE), y = NULL, colour = "arm", linetype = "arm"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")
print(p_ref)

# One panel per arm on the chosen reference, each model as its own line.
p_models <- by_model_all |>
  filter(offset_ref == OFFSET_REF, enters) |>
  select(arm, model, axis_median, all_of(names(metric_lab))) |>
  pivot_longer(all_of(names(metric_lab)), names_to = "metric", values_to = "value") |>
  mutate(metric = factor(metric_lab[metric], levels = metric_lab)) |>
  ggplot(aes(axis_median, value, group = interaction(model, axis_median >= 0), colour = model)) +
  geom_hline(yintercept = 0.5, linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_line(alpha = 0.8) +
  geom_point(size = 1) +
  facet_grid(metric ~ arm) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(title = sprintf("Each model's skill, %s offset", OFFSET_REF),
       x = sprintf("%s offset (C)", AXIS_FEATURE), y = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom", legend.text = element_text(size = 6))
print(p_models)

p_di <- curve_long(fit_di$profiles |> filter(n_models > 0)) |>
  ggplot(aes(axis_median, value, colour = metric)) +
  geom_line(linewidth = 0.8) +
  geom_point() +
  geom_hline(yintercept = 0.5, linetype = 3) +
  geom_vline(xintercept = aoa_threshold, linetype = 2) +
  labs(title = "The retired axis, kept as evidence (per model, then averaged)",
       x = "Dissimilarity index (frozen ruler)", y = NULL, colour = NULL) +
  theme_minimal()
print(p_di)

ggsave("output/pl2/reliability_curves_by_ref.png", p_ref, width = 9, height = 8, dpi = 150)
ggsave("output/pl2/reliability_curves_by_model.png", p_models, width = 10, height = 8, dpi = 150)
ggsave("output/pl2/reliability_curve_di.png", p_di, width = 7, height = 4.5, dpi = 150)

# The pooled-method figures are not redrawn; remove them so none is mistaken for current.
for (f in c("output/pl2/reliability_curve_auc.png", "output/pl2/reliability_curve_oc.png",
            "output/pl2/reliability_separation.png")) {
  if (file.exists(f)) file.remove(f)
}

# sessionInfo ####

sessioninfo::session_info()
