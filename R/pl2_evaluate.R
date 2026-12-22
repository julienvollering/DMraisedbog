# Cross-validation along the temperature gradient ####

# PURPOSE: Fits and scores the forests of the four cross-validation arms and writes every held-out prediction, its dissimilarity index, and per-class skill per fold.

# REPORTED IN: Methods, "Partitions and cross-validation arms"; Results, "Cross-validated
# skill"; tbl-cv; S3 Table. The held-out predictions are read on by pl2_fitErrorProfiles.R
# (fig-skill, S5 Table, S3 Fig, the area-of-applicability threshold). History:
# plan_skillRevision.md, plan_EUintegration.md.

# One learner throughout, the production recipe: a balanced 3-class rfsrc() (case.wt =
# make.wt(y), sampsize = make.size(y)); the predicted class is the argmax of the class
# probabilities, so there is no threshold to optimise. The arms:
#
#   lopo        5 forests, each trained on four partitions and scored on the fifth
#   truncation  5 forests, each trained on every row colder than a bio10 cutoff inside the
#               warmest partition and scored on every warmer row
#   cumulative  8 forests, trained on partitions 1..k (or k..5) and scored on the rest
#               (sensitivity: S3 and S5 Table)
#   pairwise    5 forests, each trained on one partition and scored on each of the other
#               four (sensitivity: S3 Table, S3 Fig caption)
#
# In every arm the MODEL, not the train-test pair and not the row, is the unit that skill is
# computed in (skill_by_model() in R/functions.R). Skill is computed over all test rows, by
# data block (Norway, Europe), and by position relative to the raised bogs' bio10 range.
library(readr)
library(dplyr)
library(randomForestSRC)
library(tidyr)
library(purrr)

source("R/functions.R")
source("R/config.R")

## Configuration ####

NTREE <- 1000

# Warm-truncation arm: bio10 cutoffs. Each forest trains on
# every row below t and is scored on every row at or above it. Chosen inside the warm
# partition so the forests have seen most of the bogs (1,494-1,831 of 1,864), like the
# production model, while their held-out raised bogs (370-33) still reach the offsets the
# SSP3-7.0 mapped bogs sit at.
TRUNCATION_THRESHOLDS <- c(15.95, 16.25, 16.5, 16.75, 17.0)

record_settings(
    "R/pl2_evaluate.R",
    ntree = NTREE,
    arms = c("pairwise", "lopo", "cumulative", "truncation"),
    seed_rule = "pairwise -(1000 + train partition); lopo -(2000 + p); cumulative -(3000 + 10 * first + last); truncation -(4000 + 100 * t)",
    truncation_thresholds = TRUNCATION_THRESHOLDS,
    pairwise_models = "one per training partition",
    cumulative_models = "warm side 1..k, k = 1..4; cold side k..5, k = 5..2"
)

## Load data ####

input_file <- paste0(
    "output/pl2/modeling_frame_regional_partitioned_",
    "topfeature",
    ".csv"
)

cat("Loading data from:", input_file, "\n")
mf <- read_csv(input_file, show_col_types = FALSE)

# Extract training data (current scenario only)
train_data <- mf |>
    filter(scenario == "current") |>
    dplyr::select(-scenario) |> # Keep partition, response, dataset, predictors, x, y
    mutate(response = factor(response, levels = RESPONSE_LEVELS))

cat("Total observations:", nrow(train_data), "\n")
cat(
    "Partitions:",
    paste(sort(unique(train_data$partition)), collapse = ", "),
    "\n\n"
)
print(table(train_data$dataset, train_data$response))
cat("\n")

# Get predictor names. `dataset` is excluded alongside the coordinates and the partition
# label: it is bookkeeping used to split the *reporting*, and a forest allowed to split
# on it could learn "EU" as a shortcut for the warm flank instead of learning climate.
# `envelope_side` joins that list: it is a label describing where a row sits on the
# stratifying axis, so a forest allowed to split on it would be reading the fold design
# rather than the climate.
predictor_names <- setdiff(
    names(train_data),
    c("response", "partition", "envelope_side", "dataset", "x", "y")
)
assert_no_bookkeeping(predictor_names)
cat("Number of predictors:", length(predictor_names), "\n\n")

## Load the frozen DI ruler ####

# All three parts of the metric -- weights, scaling, normalisation constant -- come from
# pl2_freezeDIRuler.R, which derives them once from the pooled training frame. Nothing is
# derived per fold here.
#
# This is what makes the held-out rows' DI comparable between folds and with the DI of the
# projection, so that the area-of-applicability threshold can be taken from the first and
# applied to the second. A constant per fold would not be: those span a factor of 1.75.
ruler <- readRDS("output/pl2/di_ruler_production.rds")
weights <- ruler$weights
stopifnot(all(names(weights) %in% predictor_names))

cat("Frozen DI ruler:", length(weights), "metric variables |",
    "normalisation constant", round(ruler$train_avg_dist, 5), "\n")
cat("Top 5 metric weights:\n")
print(round(head(weights, 5), 5))
cat("\n")

## Cross-validation ####

# LOPO trains on nearly as many rows as the production model, so its skill is the one quoted
# for it. Pairwise trains on one partition, so it confounds extrapolation with a small
# training set, and its DI is systematically higher: rows of different arms are never pooled.

unique_partitions <- sort(unique(train_data$partition[
    !is.na(train_data$partition)
]))
n_partitions <- length(unique_partitions)

# The balanced 3-class forest for one training set. Seeded (rfsrc takes a negative
# integer), so two runs of unchanged code give identical CV numbers and the run-to-run diff
# in RUNALL separates code changes from forest noise.
fit_fold_model <- function(train_fold, seed) {
    cat("Training balanced 3-class RF (ntree =", NTREE, ") on", nrow(train_fold), "rows...\n")

    fold_train_df <- train_fold |>
        dplyr::select(response, all_of(predictor_names)) |>
        as.data.frame()
    fold_train_df$response <- droplevels(fold_train_df$response)

    model_brf <- rfsrc(
        formula = response ~ .,
        data = fold_train_df,
        ntree = NTREE,
        case.wt = randomForestSRC:::make.wt(fold_train_df$response),
        sampsize = randomForestSRC:::make.size(fold_train_df$response),
        importance = FALSE,
        seed = seed
    )

    cat("  Per-tree balanced sample size:", model_brf$sampsize, "\n\n")
    model_brf
}

# One fold, whichever arm it belongs to. Everything that defines the learner and the
# metric lives here, so the arms cannot drift apart: same NTREE, same balanced recipe,
# same frozen ruler, same argmax rule. `model_brf` must have been fitted on `train_fold` by
# fit_fold_model(); it is passed in so the pairwise arm can score one forest on several
# test partitions.
run_fold <- function(train_fold, test_fold, model_brf, arm, train_label, test_label) {
    cat(paste(rep("=", 80), collapse = ""), "\n")
    cat("[", arm, "] train:", train_label, "| test:", test_label, "\n")
    cat(paste(rep("=", 80), collapse = ""), "\n\n")

    cat("Training observations:", nrow(train_fold), "\n")
    print(table(train_fold$dataset, train_fold$response))
    cat("\nTest observations:", nrow(test_fold), "\n")
    print(table(test_fold$dataset, test_fold$response))
    cat("\n")

    ## Weighted Euclidean DI, on the frozen ruler ####

    # Per test row. Scaling AND normalisation constant both come from the production
    # training frame, so this DI is comparable across folds and with the DI of the future
    # projection. The nearest-neighbour distance is still measured against THIS fold's
    # training rows -- that part is what makes it a cross-validation rather than an
    # in-sample distance, and it is also why the arms sit on different DI scales.
    DI_result <- calculate_weighted_di(
        train_data = train_fold[, names(weights)],
        test_data = test_fold[, names(weights)],
        weights = weights,
        scaling = ruler$scaling,
        train_avg_dist = ruler$train_avg_dist,
        verbose = TRUE
    )

    cat(
        "  Test DI - mean:", round(mean(DI_result$DI), 4),
        ", median:", round(median(DI_result$DI), 4),
        ", max:", round(max(DI_result$DI), 4), "\n"
    )

    ## Evaluate the balanced 3-class forest ####

    stopifnot(model_brf$n == nrow(train_fold))

    test_pred <- predict(
        model_brf,
        newdata = test_fold |>
            dplyr::select(all_of(predictor_names)) |>
            as.data.frame()
    )

    # Probability simplex over the classes the fold could learn; a class absent from the
    # train fold gets probability 0 rather than a missing column.
    prob_matrix <- matrix(
        0,
        nrow = nrow(test_fold),
        ncol = length(RESPONSE_LEVELS),
        dimnames = list(NULL, RESPONSE_LEVELS)
    )
    prob_matrix[, colnames(test_pred$predicted)] <- test_pred$predicted
    assert_simplex(prob_matrix, "CV test fold")

    # No threshold: the balanced forest has already corrected the prior, so the label is
    # the argmax of the simplex.
    test_pred_class <- RESPONSE_LEVELS[max.col(prob_matrix, ties.method = "first")]

    ## Metrics: overall, by dataset block, and by position on the stratifying axis ####

    metrics_overall <- calculate_multiclass_metrics(
        predicted_class = test_pred_class,
        true_class = test_fold$response,
        predicted_prob = prob_matrix,
        levels = RESPONSE_LEVELS
    )

    cat("\n  Confusion matrix (rows = actual):\n")
    print(metrics_overall$confusion)
    cat("\n  Macro G-mean:", round(metrics_overall$summary$Gmean_macro, 4), "\n\n")

    # Same metrics restricted to a subset of the test rows. Used for both the dataset
    # blocks and the envelope sides so the two are computed identically. Returns a `slice`
    # column rather than a grouping-specific one; `slice_type` records which grouping it
    # came from.
    slice_metrics <- function(keep, slice_type, slice_val) {
        if (!any(keep)) {
            return(NULL)
        }
        m <- calculate_multiclass_metrics(
            predicted_class = test_pred_class[keep],
            true_class = test_fold$response[keep],
            predicted_prob = prob_matrix[keep, , drop = FALSE],
            levels = RESPONSE_LEVELS
        )
        recalls <- m$by_class |>
            dplyr::select(class, recall) |>
            pivot_wider(
                names_from = class, values_from = recall, names_prefix = "recall_"
            )
        fprs <- m$by_class |>
            mutate(fpr = 1 - specificity) |>
            dplyr::select(class, fpr) |>
            pivot_wider(names_from = class, values_from = fpr, names_prefix = "fpr_")
        bind_cols(
            tibble(slice_type = slice_type, slice = slice_val),
            m$summary, recalls, fprs
        )
    }

    metrics_slices <- bind_rows(
        slice_metrics(rep(TRUE, nrow(test_fold)), "all", "all"),
        sort(unique(test_fold$dataset)) |>
            map_dfr(function(ds) {
                slice_metrics(test_fold$dataset == ds, "dataset", ds)
            }),
        # Position relative to the presence envelope. `above` holds no presences at all --
        # it is the region beyond the warmest bog, which is where the projection goes --
        # so recall_bog is NA there by construction and fpr_bog is the number that
        # matters: it says whether the model correctly withholds the bog label outside the
        # envelope. `below` is the opposite flank and must not be pooled with it.
        sort(unique(test_fold$envelope_side)) |>
            map_dfr(function(es) {
                slice_metrics(test_fold$envelope_side == es, "envelope_side", es)
            })
    )

    cat("  By slice:\n")
    print(as.data.frame(metrics_slices), row.names = FALSE)
    cat("\n")

    ## Assemble ####

    predictions_test <- tibble(
        arm = arm,
        train_partition = train_label,
        test_partition = test_label,
        x = test_fold$x,
        y = test_fold$y,
        dataset = test_fold$dataset,
        envelope_side = test_fold$envelope_side,
        response = as.character(test_fold$response),
        pred_class = test_pred_class,
        prob_nonpeat = prob_matrix[, "nonpeat"],
        prob_otherpeat = prob_matrix[, "otherpeat"],
        prob_bog = prob_matrix[, "bog"],
        DI = DI_result$DI
    )

    metrics_test <- metrics_slices |>
        mutate(
            arm = arm,
            train_partition = train_label,
            test_partition = test_label,
            .before = 1
        ) |>
        mutate(
            n_train = nrow(train_fold)
        )

    list(
        predictions = predictions_test,
        metrics = metrics_test
    )
}

# Initialize results storage
predictions_all <- list()
metrics_all <- list()

collect <- function(res) {
    predictions_all[[length(predictions_all) + 1]] <<- res$predictions
    metrics_all[[length(metrics_all) + 1]] <<- res$metrics
}

## Arm 1: pairwise ####

# One forest per training partition, scored on each of the other k - 1 partitions. The
# k(k - 1) train-test pairs therefore come from k models, and the pairs that share a
# training partition share a model: the independent unit is the training partition, not the pair
# (spec diff M1).
cat("Arm 1 -- pairwise\n")
cat("  Partitions (= models):", n_partitions, "\n")
cat("  Train-test pairs:", n_partitions * (n_partitions - 1), "\n\n")

for (train_partition in unique_partitions) {
    train_fold <- train_data |> filter(partition == train_partition)
    model_pairwise <- fit_fold_model(
        train_fold,
        seed = -(1000L + as.integer(train_partition))
    )

    for (test_partition in setdiff(unique_partitions, train_partition)) {
        collect(run_fold(
            train_fold = train_fold,
            test_fold = train_data |> filter(partition == test_partition),
            model_brf = model_pairwise,
            arm = "pairwise",
            train_label = as.character(train_partition),
            test_label = as.character(test_partition)
        ))
    }

    rm(model_pairwise)
    gc()
}

## Arm 2: leave-one-partition-out ####

cat("\nArm 2 -- leave-one-partition-out\n")
cat("  Folds:", n_partitions, "\n\n")

for (p in unique_partitions) {
    train_fold <- train_data |> filter(!is.na(partition), partition != p)
    collect(run_fold(
        train_fold = train_fold,
        test_fold = train_data |> filter(partition == p),
        model_brf = fit_fold_model(train_fold, seed = -(2000L + as.integer(p))),
        arm = "lopo",
        train_label = paste0("all-but-", p),
        test_label = as.character(p)
    ))
}

## Arm 3: cumulative ####

# A sensitivity arm (S3 and S5 Table). A cumulative forest trains on every partition from one
# end of the axis up to k and is scored on the rest. The forests with the lowest cuts saw only
# the coldest bogs, and over-call raised bog when asked to extend 2-3 C.
#
#   warm side: train on partitions 1..k, score k+1..5   (k = 1..4)
#   cold side: train on partitions k..5, score 1..k-1   (k = 5..2), the mirror
#
# 8 models. Each row of partition p is scored by the p - 1 warm-side models below it and
# the 5 - p cold-side models above it: k - 1 = 4 times, as under pairwise. The model label
# is the range of training partitions ("1..3", "3..5"); the two one-partition models
# repeat the pairwise fits on partitions 1 and 5 (different seeds), and the two
# k-1-partition models are the LOPO fits holding out 5 and 1.
cat("\nArm 3 -- cumulative\n")
cumulative_designs <- c(
    map(unique_partitions[-n_partitions], ~ unique_partitions[unique_partitions <= .x]),
    map(rev(unique_partitions[-1]), ~ unique_partitions[unique_partitions >= .x])
)
cat("  Models:", length(cumulative_designs), "\n\n")

for (train_set in cumulative_designs) {
    train_label <- paste0(min(train_set), "..", max(train_set))
    train_fold <- train_data |> filter(partition %in% train_set)
    model_cumulative <- fit_fold_model(
        train_fold,
        seed = -(3000L + 10L * as.integer(min(train_set)) + as.integer(max(train_set)))
    )

    for (test_partition in setdiff(unique_partitions, train_set)) {
        collect(run_fold(
            train_fold = train_fold,
            test_fold = train_data |> filter(partition == test_partition),
            model_brf = model_cumulative,
            arm = "cumulative",
            train_label = train_label,
            test_label = as.character(test_partition)
        ))
    }

    rm(model_cumulative)
    gc()
}

## Arm 4: warm truncation ####

# The same family as the cumulative arm -- train below a bio10 cutoff, score above it -- but
# the cutoffs sit inside the warm partition, not at the partition boundaries. These forests
# have seen most of the gradient, as the production model has, and are asked to extend about
# as far as the projection does. Rows are split on bio10 itself, not on partitions.
cat("\nArm 4 -- warm truncation\n")
cat("  Thresholds (bio10):", paste(TRUNCATION_THRESHOLDS, collapse = ", "), "\n\n")

for (t in TRUNCATION_THRESHOLDS) {
    below <- train_data[[PARTITION_AXIS]] < t
    train_fold <- train_data[below, ]
    collect(run_fold(
        train_fold = train_fold,
        test_fold = train_data[!below, ],
        model_brf = fit_fold_model(train_fold, seed = -(4000L + as.integer(round(100 * t)))),
        arm = "truncation",
        train_label = sprintf("below-%.2f", t),
        test_label = sprintf("above-%.2f", t)
    ))
}

## Combine and save results ####

cat("\n", paste(rep("=", 80), collapse = ""), "\n")
cat("SAVING RESULTS\n")
cat(paste(rep("=", 80), collapse = ""), "\n\n")

predictions_combined <- bind_rows(predictions_all)
metrics_combined <- bind_rows(metrics_all)

# Row accounting. LOPO scores every training row exactly once; pairwise scores every row
# once per training partition other than its own, i.e. k - 1 times. A row missing from
# either arm means a partition was silently dropped somewhere upstream.
scored <- predictions_combined |>
    count(arm, x, y, dataset, response, name = "times")
stopifnot(
    sum(scored$arm == "lopo") == nrow(train_data),
    all(scored$times[scored$arm == "lopo"] == 1L),
    sum(scored$arm == "pairwise") == nrow(train_data),
    all(scored$times[scored$arm == "pairwise"] == n_partitions - 1L),
    sum(scored$arm == "cumulative") == nrow(train_data),
    all(scored$times[scored$arm == "cumulative"] == n_partitions - 1L),
    # Truncation: a row is scored once per threshold at or below its bio10.
    sum(predictions_combined$arm == "truncation") ==
        sum(vapply(TRUNCATION_THRESHOLDS, function(t) sum(train_data[[PARTITION_AXIS]] >= t), numeric(1)))
)
cat("Row accounting: every training row scored once under LOPO and",
    n_partitions - 1L, "times under pairwise and under cumulative\n\n")

# Save predictions
predictions_file <- "output/pl2/predictions_cv_topfeature.csv"
write_csv(predictions_combined, predictions_file)
cat("Saved predictions to:", predictions_file, "\n")
cat("  Rows:", nrow(predictions_combined), "\n\n")

# Save metrics
metrics_file <- "output/pl2/metrics_cv_topfeature.csv"
write_csv(metrics_combined, metrics_file)
cat("Saved metrics to:", metrics_file, "\n")
cat("  Rows:", nrow(metrics_combined), "\n\n")

## Summary ####

# Means over folds by arm and slice, for the log; ms/make_figures.R builds tbl-cv and S3 Table
# from the two files above.
metrics_combined |>
    group_by(arm, slice_type, slice) |>
    summarise(
        n_folds = n(),
        n_rows = sum(n),
        median_n_train = median(n_train),
        across(
            c(macro_auc, Gmean_macro, recall_bog, recall_otherpeat, recall_nonpeat, fpr_bog),
            ~ round(mean(.x, na.rm = TRUE), 3)
        ),
        .groups = "drop"
    ) |>
    as.data.frame() |>
    print(row.names = FALSE)

# sessionInfo ####

sessioninfo::session_info()
