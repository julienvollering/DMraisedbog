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
# WHICH ARM CALIBRATES (CV_ARM; plan_skillRevision.md D3). The predictions file holds three
# arms (pl2_evaluate.R), each profiled separately, never pooled:
#  - cumulative (calibrates): forests trained on partitions 1..k and scored on k+1..5, and
#    the mirror on the cold side. They learn the temperature gradient from one end and are
#    asked to extend it, which is what the production model does under warming; their
#    training sets grow towards the production model's.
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

source("R/functions.R")
source("R/config.R")

## Configuration ####

CV_ARM <- "cumulative"
SENSITIVITY_ARMS <- c("pairwise", "lopo")
COMPARE_ARM <- "lopo"
ARMS <- c(CV_ARM, SENSITIVITY_ARMS)

PROFILE_AXIS <- "offset"
AXIS_FEATURE <- PARTITION_AXIS

# Both references are profiled; OFFSET_REF is the one written as `profiles` and read by the
# map. D4, decided by JV 2026-12-21 on reliability_curves_by_ref.png: the warmest training
# bog (edge).
OFFSET_REFS <- c("median", "edge")
OFFSET_REF <- "edge"

# The map reads the curve only BEYOND the warmest training bog (offset > MAP_OFFSET_MIN).
# No held-out row is ever inside its model's bio10 range, because the partitions do not
# overlap on bio10: warm-side models are scored only on rows warmer than their warmest bog
# (edge offset >= 0), cold-side models only on rows colder than partition 4's warmest bog
# while their own warmest bog is partition 5's 18.05 C (edge offset <= -2.1). So negative
# edge offsets in the CV are COLD extrapolation, while on the map they mean inside the
# production model's range. The two are not the same situation, and cells inside the range
# get no curve value rather than one borrowed from cold extrapolation (notebook 2026-12-21).
MAP_OFFSET_MIN <- 0

# 1 C bins, open at both ends. Chosen before the per-model curves were seen (plan D5).
BIN_EDGES <- c(-Inf, seq(-5, 3, by = 1), Inf)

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

# Training partitions from the model label: "3" (pairwise), "all-but-3" (lopo), "1..3"
# (cumulative).
train_partitions <- function(label) {
  if (grepl("^all-but-", label)) {
    setdiff(all_partitions, as.integer(sub("^all-but-", "", label)))
  } else if (grepl("\\.\\.", label)) {
    ends <- as.integer(strsplit(label, "..", fixed = TRUE)[[1]])
    seq(ends[1], ends[2])
  } else {
    as.integer(label)
  }
}

ref_stat <- list(median = median, edge = max)

model_ref <- preds |>
  distinct(arm, model, train_partition) |>
  mutate(
    train_set = map(train_partition, train_partitions),
    ref_median = map_dbl(train_set, ~ median(bog_axis$value[bog_axis$partition %in% .x])),
    ref_edge = map_dbl(train_set, ~ max(bog_axis$value[bog_axis$partition %in% .x])),
    n_train_bog = map_int(train_set, ~ sum(bog_axis$partition %in% .x))
  ) |>
  select(-train_set)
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
aoa_by_arm <- preds |>
  group_by(arm) |>
  summarise(aoa_threshold = tukey_fence(DI), .groups = "drop")
aoa_threshold <- aoa_by_arm$aoa_threshold[aoa_by_arm$arm == CV_ARM]

cat("\nAOA threshold (Tukey fence of held-out DI) by arm:\n")
print(as.data.frame(aoa_by_arm), row.names = FALSE, digits = 4)
cat("  read by the map:", round(aoa_threshold, 4), "(", CV_ARM, ")\n\n")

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
      enters = n_pos >= MIN_POS & n_neg >= MIN_NEG,
      bin_lo = edges[bin],
      bin_hi = edges[bin + 1]
    )

  agg <- aggregate_skill(by_model, by = "bin", min_pos = MIN_POS, min_neg = MIN_NEG,
                         metrics = AGG_METRICS)

  # The bin's location: the median axis value over the rows of the models that entered it
  # (a location, not a metric, so rows may pool). Bins no model entered keep the median
  # over all their rows, for labelling.
  entered <- by_model |> filter(enters) |> select(model, bin)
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
    mutate(n_models = coalesce(n_models, 0L)) |>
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

# The bootstrap-interval file of the pooled method is gone (plan D6). Removed rather than
# left behind, so nothing downstream reads a stale interval.
if (file.exists("output/pl2/error_profiles_ci.csv")) {
  file.remove("output/pl2/error_profiles_ci.csv")
}

cat("\nWrote output/pl2/error_profiles.rds (+ six CSVs)\n")

## Figures ####

metric_lab <- c(auc_bog = "AUC, raised bog vs rest", recall_bog = "recall (raised bog)",
                fpr_bog = "false-positive rate (raised bog)")
arm_col <- c(cumulative = "#1b4f9c", pairwise = "#d95f02", lopo = "grey35")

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
  scale_linetype_manual(values = c(cumulative = 1, pairwise = 2, lopo = 4)) +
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
