# What separates the bog polygons that stay bog under SSP1-2.6 from those that do not ####

# PURPOSE: Of the Lyngstad polygons predicted raised bog today, compares those still predicted bog under SSP1-2.6 with those that become non-peat: per-predictor differences, and how well each predictor set separates the two groups under leave-block-out CV.

# REPORTED IN: Methods, "Which raised bogs persist"; Results, "Which raised bogs
# persist, and their protection"; S9 Table. Not reported, tagged below: the univariate table except gdd10,
# the checks on pooling over block forests, the within-block AUC, and the plots.

# pl2_compareScenarios.R finds that ~19% of the polygons predicted bog today stay bog under
# SSP1-2.6 and ~77% become non-peat, with no obvious geographic pattern on the national map.
# This script asks whether the two groups differ systematically, and in what: current
# climate, future climate, the change between them, or the static predictors (terrain,
# palaeoclimate). Reads pipeline outputs only; no model is fitted that enters anything
# downstream.
#
# SPATIAL BLOCKS. Neighbouring polygons nearly always share their group (nearest-neighbour
# test below; median neighbour distance ~1 km), so an OOB or random-CV forest separates the
# groups with any predictor set, static terrain included, by recognising places. The
# separability forests are therefore cross-validated by leaving out spatial blocks of
# polygons, swept over block sizes: a set whose separation survives the largest blocks
# separates the groups by a relationship that transfers between regions, not by place.
# gdd10 alone is the reference set: the strongest univariate separator, which a forest can
# only use as a threshold.
#
# An exact group-Shapley decomposition of P(bog) was tried during exploration (notebook
# 2026-11-19 (b)) and dropped: only a high-level plausibility check is wanted. It is in the
# git history of this file (commit 64ad7ab).

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(sf)
library(terra)
library(randomForestSRC)

source("R/functions.R")
source("R/config.R")

MILD <- MILD_SCENARIO

# Block sizes (km) at which the complete-linkage tree of polygon centroids is cut.
BLOCK_KM <- c(20, 50, 100, 200)
SEP_NTREE <- 500
NN_PERMUTATIONS <- 2000

record_settings(
  "R/pl2_persistenceSeparation.R",
  scenario = MILD,
  groups = "persist = argmax bog today and under the scenario; lost = bog today, non-peat under the scenario",
  polygon_summary = "equal-weight mean of each predictor over the polygon's 250 m cells",
  block_km = BLOCK_KM,
  block_method = "complete-linkage clusters of polygon centroids (EPSG:3035)",
  separability_ntree = SEP_NTREE,
  nn_permutations = NN_PERMUTATIONS,
  scale_check = "OOB mixing test (block-structured forest assignment vs mean OOB score)"
)

## Polygon-mean predictors of the polygons predicted bog today ####

poly <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE) |>
  filter(class_current == "bog") |>
  arrange(ID) |>
  mutate(group = case_when(
    class_mild == "bog" ~ "persist",
    class_mild == "nonpeat" ~ "lost",
    TRUE ~ "otherpeat"
  ))
count(poly, group)

lyngstad <- st_read("data/DMraisedbog.gpkg", layer = "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(3035) |>
  vect()
lyngstad <- lyngstad[poly$ID]

ruler <- readRDS("output/pl2/di_ruler_production.rds")
PRED <- ruler$predictor_names
DYN <- ruler$metric_names
STATIC <- setdiff(PRED, DYN)

cells_of <- function(path) {
  terra::extract(rast(path)[[PRED]], lyngstad, cells = TRUE) |>
    as_tibble() |>
    mutate(ID = poly$ID[ID])
}
cells_now <- cells_of("output/pl2/scenario_current.tif")
cells_fut <- cells_of(paste0("output/pl2/scenario_future", scenario_suffix(MILD), ".tif"))
stopifnot(identical(cells_now$cell, cells_fut$cell))
keep <- complete.cases(cells_now[PRED]) & complete.cases(cells_fut[PRED])
cells_now <- cells_now[keep, ]
cells_fut <- cells_fut[keep, ]

# Polygon means (equal cell weights, as terra's zonal mean) and the future-minus-current
# change of the dynamic predictors.
pmean <- function(cells) cells |> group_by(ID) |> summarise(across(all_of(PRED), mean))
pnow <- pmean(cells_now)
pfut <- pmean(cells_fut)
pdel <- pfut |> mutate(across(all_of(DYN), \(v) v - pnow[[cur_column()]]))
stopifnot(identical(pnow$ID, poly$ID))

two <- poly$group %in% c("persist", "lost")
y <- poly$group[two] == "persist"

## 1. Per-predictor differences ####

# Standardised mean difference (persist - lost, pooled SD) and univariate AUC (persist
# ranked high), for the current value, the future value and the change. Results quote the AUC
# of present-day gdd10; the other rows are NOT REPORTED, kept as the screen that found it.
auc1 <- function(x, y) {
  r <- rank(x)
  (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
}
smd_tbl <- function(df, vars, what) {
  map_dfr(vars, function(v) {
    x <- df[[v]][two]
    tibble(
      what, variable = v,
      mean_persist = mean(x[y]), mean_lost = mean(x[!y]),
      smd = (mean(x[y]) - mean(x[!y])) / sqrt((var(x[y]) + var(x[!y])) / 2),
      auc = auc1(x, y)
    )
  })
}
smd <- bind_rows(
  smd_tbl(pnow, PRED, "current"),
  smd_tbl(pfut, DYN, "future"),
  smd_tbl(pdel, DYN, "change")
) |>
  mutate(
    vi_weight = ruler$weights[variable],
    auc_dist = abs(auc - 0.5)
  ) |>
  arrange(desc(auc_dist))
write_csv(smd, "output/pl2/persistence_univariate.csv", append = FALSE)

smd |>
  group_by(variable) |>
  filter(any(auc_dist > 0.25)) |>
  ungroup() |>
  mutate(variable = reorder(variable, -abs(smd), max)) |>
  ggplot(aes(smd, variable, colour = what)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(size = 2) +
  labs(
    x = "standardised difference, persist - lost", y = NULL, colour = NULL,
    title = "Predictors with |AUC - 0.5| > 0.25"
  ) +
  theme_bw(9)

## 2. Spatial structure ####

# Is a polygon's nearest neighbour more often in the same group than chance? (Permutation
# of labels among the persist / lost polygons.)
cent <- centroids(lyngstad) |> crds()
D <- as.matrix(dist(cent[two, ]))
diag(D) <- Inf
nn <- apply(D, 1, which.min)
same_obs <- mean(y[nn] == y)
set.seed(1)
same_perm <- replicate(NN_PERMUTATIONS, {
  yp <- sample(y)
  mean(yp[nn] == yp)
})
nn_tbl <- tibble(
  same_group_obs = same_obs,
  same_group_perm_mean = mean(same_perm),
  p_value = mean(same_perm >= same_obs),
  persist_nn_persist = mean(y[nn][y]),
  median_nn_dist_km = median(D[cbind(seq_along(nn), nn)]) / 1000
)
write_csv(nn_tbl, "output/pl2/persistence_nearest_neighbour.csv", append = FALSE)
nn_tbl

## 3. Separability under leave-block-out CV ####

# AUC of a small balanced forest that predicts persist / lost from one predictor set,
# cross-validated by leaving out one spatial block at a time, at each block size.
tree_cent <- hclust(dist(cent[two, ]), method = "complete")
blocks <- map(set_names(BLOCK_KM), \(km) cutree(tree_cent, h = km * 1000))
blocks_tbl <- imap_dfr(blocks, \(b, km) tibble(block_km = as.numeric(km), block = b, y)) |>
  count(block_km, block, y)
write_csv(blocks_tbl, "output/pl2/persistence_blocks.csv", append = FALSE)

sets <- list(
  gdd10_only = pnow["gdd10"],
  static = pnow[STATIC],
  current_climate = pnow[DYN],
  future_climate = pfut[DYN],
  climate_change = setNames(pdel[DYN], paste0("d_", DYN)),
  static_plus_future = pfut[PRED],
  static_plus_current = pnow[PRED]
)

# POOLED OVER BLOCK FORESTS. `block_cv_auc`, the AUC of S9 Table, ranks the
# out-of-block scores of all the block forests together, so it compares one forest's score
# against another's. That is the usual spatial-CV statistic, and the question the block
# design asks (does the relationship transfer between regions?), PROVIDED the forests score
# on a common scale. The two checks are NOT REPORTED; they are kept because the pooled AUC
# rests on them. If the scales differ, pooled rows can show separation no forest has (the
# error found in the skill curves, 2026-12-21), and here the risk is real because most
# blocks hold one group only. Two checks, written out with each AUC:
#
#  - MIXING TEST (all sets). A polygon is out-of-bag for some trees of every forest that
#    trained on it, so it has comparable OOB scores from several forests. `auc_oob_common`
#    scores each polygon by its mean OOB score over those forests (one common scale);
#    `auc_oob_mixed` scores all polygons of a block by ONE forest, drawn at random per block
#    from those that trained on it, as the real design does (mean over MIX_REPS draws).
#    `auc_oob_single` is the reference without mixing at the same noise level: one forest
#    scores every polygon it has an OOB score for (mean over forests). `mixing_effect` =
#    mixed - single is what mixing forests block by block does to the AUC; near zero or
#    negative means mixing does not inflate it and the pooled AUC stands. (Common - single
#    is only the gain from averaging scores over forests.) The levels
#    of these OOB AUCs are not blocked (neighbours are in training) and are not reported.
#  - CURVES (single-predictor sets). Each block forest's P(persist) along the predictor on a
#    common grid (`persistence_block_curves.csv`): the same question, drawn.
#
# The within-block AUC (one forest per block, blocks with >= MIN_PER_GROUP polygons of each
# group) answers a different question, separation within a region, and is kept as a
# diagnostic only.
MIN_PER_GROUP <- 5
MIX_REPS <- 200
N_GRID <- 100
block_cv_auc <- function(d, block, set_name, km) {
  p <- numeric(nrow(d))
  within <- c()
  ids <- sort(unique(block))
  oob <- matrix(NA_real_, nrow(d), length(ids))
  one_pred <- ncol(d) == 2
  if (one_pred) grid <- data.frame(seq(min(d[[1]]), max(d[[1]]), length.out = N_GRID)) |>
    setNames(names(d)[1])
  curves <- list()
  for (j in seq_along(ids)) {
    b <- ids[j]
    tr <- block != b
    f <- rfsrc(y ~ ., d[tr, , drop = FALSE], ntree = SEP_NTREE,
      case.wt = randomForestSRC:::make.wt(d$y[tr]), seed = -1)
    p[!tr] <- predict(f, d[!tr, , drop = FALSE])$predicted[, "TRUE"]
    oob[tr, j] <- f$predicted.oob[, "TRUE"]
    if (sum(y[!tr]) >= MIN_PER_GROUP && sum(!y[!tr]) >= MIN_PER_GROUP) {
      within <- c(within, calculate_ovr_auc(p[!tr], y[!tr], model = b))
    }
    if (one_pred) {
      curves[[j]] <- tibble(set = set_name, block_km = km, block = b,
                            x = grid[[1]], p_persist = predict(f, grid)$predicted[, "TRUE"])
    }
  }
  # Mixing test: block c's polygons scored by one forest j != c, drawn per block.
  common <- rowMeans(oob, na.rm = TRUE)
  # The no-mixing reference at the same noise level: one forest scores all the polygons it
  # has an OOB score for; averaged over forests.
  single <- vapply(seq_along(ids), function(j) {
    ok <- !is.na(oob[, j])
    auc1(oob[ok, j], y[ok])
  }, numeric(1))
  set.seed(7)
  mixed <- replicate(MIX_REPS, {
    pick <- vapply(seq_along(ids), function(c) sample(setdiff(seq_along(ids), c), 1), integer(1))
    score <- oob[cbind(seq_len(nrow(d)), pick[match(block, ids)])]
    ok <- !is.na(score)
    auc1(score[ok], y[ok])
  })
  list(
    summary = tibble(
      block_cv_auc = auc1(p, y),
      auc_oob_common = auc1(common, y),
      auc_oob_single = mean(single),
      auc_oob_mixed = mean(mixed),
      mixing_effect = mean(mixed) - mean(single),
      scale_sd_median = median(apply(oob, 1, sd, na.rm = TRUE), na.rm = TRUE),
      auc_within_blocks = if (length(within)) mean(within) else NA_real_,
      auc_within_blocks_min = if (length(within)) min(within) else NA_real_,
      auc_within_blocks_max = if (length(within)) max(within) else NA_real_,
      n_blocks_within = length(within)
    ),
    curves = bind_rows(curves)
  )
}
sep_runs <- imap(sets, function(s, nm) {
  d <- as.data.frame(s)[two, , drop = FALSE]
  d$y <- factor(y)
  imap(blocks, \(block, km) {
    r <- block_cv_auc(d, block, nm, as.numeric(km))
    r$summary <- bind_cols(
      tibble(set = nm, n_var = ncol(d) - 1, block_km = as.numeric(km),
             n_blocks = n_distinct(block)),
      r$summary
    )
    r
  })
}) |> list_flatten()
sep <- map_dfr(sep_runs, "summary")
block_curves <- map_dfr(sep_runs, "curves")
write_csv(block_curves, "output/pl2/persistence_block_curves.csv", append = FALSE)

sep |> select(set, block_km, block_cv_auc, auc_oob_common, auc_oob_mixed, mixing_effect, scale_sd_median) |>
  mutate(across(where(is.double), ~ round(.x, 3))) |> as.data.frame() |> print(row.names = FALSE)

ggplot(block_curves, aes(x, p_persist, group = block)) +
  geom_line(alpha = 0.5) +
  facet_grid(set ~ block_km, labeller = label_both) +
  labs(x = "predictor (current, polygon mean)", y = "P(persist), one line per block forest",
       title = "Do the block forests score on a common scale?") +
  theme_bw(9)
ggsave("output/pl2/persistence_block_curves.png", width = 9, height = 3, dpi = 150)
write_csv(sep, "output/pl2/persistence_separability.csv", append = FALSE)

sep |> select(set, block_km, block_cv_auc) |> pivot_wider(names_from = block_km, values_from = block_cv_auc)
sep |> select(set, block_km, auc_within_blocks) |> pivot_wider(names_from = block_km, values_from = auc_within_blocks)

ggplot(sep, aes(block_km, block_cv_auc, colour = set)) +
  geom_line() +
  geom_point() +
  scale_x_log10(breaks = BLOCK_KM) +
  labs(x = "block size (km)", y = "leave-block-out AUC, persist vs lost", colour = NULL) +
  theme_bw(9)

## Where the two groups sit in summer-heat space ####

# NOT REPORTED: a look at the gdd10 threshold, in the knitted log only.

tibble(group = poly$group, now = pnow$gdd10, fut = pfut$gdd10) |>
  ggplot(aes(now, fut, colour = group)) +
  geom_abline(colour = "grey70") +
  geom_point(alpha = 0.7, size = 1.2) +
  scale_colour_manual(values = c(persist = "#2b6a3f", lost = "#b5651d", otherpeat = "grey50")) +
  labs(x = "gdd10, 1981-2010", y = "gdd10, SSP1-2.6 2071-2100", colour = NULL) +
  theme_bw(9)

# sessionInfo ####
sessionInfo()
