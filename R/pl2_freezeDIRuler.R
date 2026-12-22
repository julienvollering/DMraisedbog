# Freeze the dissimilarity-index ruler ####

# PURPOSE: Derives the one DI ruler -- feature weights, feature scaling, and the normalisation constant -- from the pooled training frame, so every distance measured downstream sits on a single axis.

# REPORTED IN: Methods, "Area of applicability"; S1 Text, *Dissimilarity index* (weights,
# standardisation, normalisation constant). History: plan_EUintegration.md.

# DI is an importance-weighted, scaled, normalised distance, which means it has three tunable
# parts and therefore three ways to stop being comparable between the places it is measured.
# This script fixes all three, once, and every consumer reads the result rather than deriving
# its own: the held-out rows of every cross-validation fold (pl2_evaluate.R), which set the
# area-of-applicability threshold, and the projected cells it is applied to
# (pl2_mapReliability.R). It runs before both, and depends only on the modelling frame and the
# feature weights.
#
# THE THREE PARTS, AND WHY EACH IS FROZEN:
#
#  - WEIGHTS. Raised-bog-class importance of the production learner (see
#    pl2_weightFeaturesDataPartitioning.R), restricted to projection-dynamic predictors. A
#    predictor identical in the current and future frames contributes exactly zero to a
#    current-to-future distance while still inflating the metric's denominator, so weight on
#    one is dilution, not neutrality. slope, elevation and the nine paleo_* variables are
#    identical between scenarios; the share of the weight they hold is printed below and
#    quoted in S1 Text. They stay in the MODEL; they are excluded from the METRIC.
#  - SCALING. A property of the feature space, not of a fold. Derived per fold it explodes:
#    `gsp` is near-constant inside the narrow partitions, which put partition-1 rows 1.5
#    million fold-SDs away on that one axis.
#  - NORMALISATION CONSTANT. The grand mean of pairwise training distances. Per fold it
#    rescales the axis between measurements that are supposed to lie on one scale; the
#    per-fold constants differ by a factor of 1.75.

library(readr)
library(dplyr)

source("R/functions.R")
source("R/config.R")

## Configuration ####

# Rows sampled to estimate the normalisation constant. It is the grand mean of the
# pairwise distances, so a subsample of rows estimates it without bias; computing all n^2
# pairs costs hours and buys a decimal place nothing downstream can see.
NORM_SAMPLE <- 2000
SEED <- 42

record_settings(
  "R/pl2_freezeDIRuler.R",
  norm_sample = NORM_SAMPLE,
  seed = SEED,
  weights_method = "Balanced Random Forest",
  weights_vi_column = "bog",
  metric_predictors = "projection-dynamic only"
)

## Inputs ####

mf <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE)

train <- mf |> filter(scenario == "current")

# The production training set defines the ruler, so the basis is the whole pooled current
# frame. (The partitions tile the axis and hold the same rows, but the ruler is read from
# the unpartitioned frame so that it does not depend on the partitioning, which runs later.)
predictor_names <- setdiff(
  names(train),
  c("scenario", "response", "dataset", "x", "y")
)

weights_features <- read_csv(
  "output/pl2/weights_feature_data_partitioning.csv",
  show_col_types = FALSE
)

weights <- weights_features |>
  filter(method == "Balanced Random Forest", dynamic) |>
  select(feature, median) |>
  arrange(desc(median)) |>
  tibble::deframe()

weights <- weights[names(weights) %in% predictor_names]
metric_names <- names(weights)
assert_dynamic_only(metric_names)
assert_no_bookkeeping(predictor_names)

cat("Training rows:", nrow(train), "\n")
cat(
  "Metric variables:", length(metric_names), "of", length(predictor_names),
  "predictors (projection-dynamic only)\n"
)
cat("Excluded from the metric:", paste(setdiff(predictor_names, metric_names), collapse = ", "), "\n\n")

## Derive the ruler ####

scaling <- compute_feature_scaling(train, metric_names)

# calculate_weighted_di() needs a test set, but nothing is being measured here: the
# quantity being retained is the normalisation constant it derives from `train_data`.
# One row is passed so the nearest-neighbour step is trivial.
cat("Computing the normalisation constant over the pooled training frame...\n")
ruler_fit <- calculate_weighted_di(
  train_data = train[, metric_names],
  test_data = train[1, metric_names],
  weights = weights,
  scaling = scaling,
  norm_sample = NORM_SAMPLE,
  seed = SEED,
  verbose = TRUE
)

## Note on the AOA threshold ####

# The area-of-applicability threshold is NOT derived here, and the reason is worth
# recording. The obvious construction -- each training row's distance to its nearest other
# training row, then the Tukey fence (q75 + 1.5 IQR) -- would place essentially the whole
# projection outside the area of applicability, which is not a finding but an artefact:
# with 82k densely packed rows, "distance to nearest training point" measures how DENSE
# the training set is, not how novel a NEW point can be. CAST avoids this by excluding
# same-fold neighbours.
#
# The honest reference distribution is therefore the DI of HELD-OUT rows, measured against
# the training set they were held out of. pl2_evaluate.R produces exactly that, so the
# threshold is computed in pl2_fitErrorProfiles.R where that column lives.

di_ruler <- list(
  weights = weights,
  scaling = scaling,
  train_avg_dist = ruler_fit$train_avg_dist,
  # The metric's variables and the model's, kept apart on purpose: consumers must apply
  # the ruler over `metric_names`, never over the full predictor set.
  metric_names = metric_names,
  predictor_names = predictor_names,
  n_train = nrow(train),
  norm_sample = NORM_SAMPLE,
  source = "pl2_freezeDIRuler.R"
)

saveRDS(di_ruler, "output/pl2/di_ruler_production.rds")

## Report ####

cat("\nFrozen DI ruler written to output/pl2/di_ruler_production.rds\n")
cat("  normalisation constant:", round(di_ruler$train_avg_dist, 5), "\n")
cat("  top metric weights:\n")
print(round(head(weights, 8), 5))

tibble(
  quantity = c(
    "training rows",
    "metric variables",
    "normalisation constant",
    "normalisation subsample"
  ),
  value = c(
    format(nrow(train)),
    format(length(metric_names)),
    sprintf("%.5f", di_ruler$train_avg_dist),
    format(NORM_SAMPLE)
  )
) |>
  write_csv("output/pl2/di_ruler_summary.csv", append = FALSE)

## Weight on predictors that cannot register change ####

# What the restriction to dynamic predictors removes. S1 Text quotes the static share
# (computed again in ms/_setup.R); the audit digest shows this table.
# Production ruler only: the file also holds the randomForest and glmnet cross-checks,
# whose importances are on other scales and must not be summed into the ruler's mass
# (spec diff M11).
diag <- weights_features |>
  filter(method == "Balanced Random Forest") |>
  mutate(
    status = case_when(
      !dynamic ~ "static (excluded from metric)",
      material ~ "dynamic + material (partition axis pool)",
      TRUE ~ "dynamic, not material"
    )
  )

mass <- diag |>
  group_by(status) |>
  summarise(weight_mass = sum(median), n = n(), .groups = "drop") |>
  mutate(share = weight_mass / sum(weight_mass))

cat("\nWeight mass by status (the restriction's justification):\n")
mass |>
  mutate(share = paste0(round(100 * share, 1), "%"), weight_mass = round(weight_mass, 4)) |>
  as.data.frame() |>
  print(row.names = FALSE)

write_csv(mass, "output/pl2/ruler_weight_mass.csv", append = FALSE)

# sessionInfo ####

sessioninfo::session_info()
