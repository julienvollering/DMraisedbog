# What separates the bog polygons that stay bog under SSP1-2.6 from those that do not ####

# PURPOSE: Exploratory. Of the Lyngstad polygons predicted raised bog today, ~19% stay bog
# under SSP1-2.6 and ~77% become non-peat, with no obvious geographic pattern
# (ms/figures/fig_scenarios.png). Asks (1) how different the persisting polygons are, in
# current climate, future climate, climate change and static predictors, and (2) in what
# ways the production forest tells them apart, by exact group-Shapley decomposition.
# Reads pipeline outputs only; writes to output/explore_persistence/.

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(sf)
library(terra)
library(randomForestSRC)

source("R/functions.R")
source("R/config.R")

OUT <- "output/explore_persistence"
dir.create(OUT, showWarnings = FALSE)
MILD <- MILD_SCENARIO

## Cell-level predictors inside the polygons predicted bog today ####

poly <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE) |>
  filter(class_current == "bog") |>
  arrange(ID) |>
  mutate(group = case_when(
    class_mild == "bog" ~ "persist",
    class_mild == "nonpeat" ~ "lost",
    TRUE ~ "otherpeat"
  ))

lyngstad <- st_read("data/DMraisedbog.gpkg", layer = "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(3035) |>
  vect()
lyngstad <- lyngstad[poly$ID]

ruler <- readRDS("output/pl2/di_ruler_production.rds")
PRED <- ruler$predictor_names
DYN <- ruler$metric_names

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
saveRDS(list(poly = poly, now = cells_now, fut = cells_fut), file.path(OUT, "cells.rds"))

## 1. How different are they? ####

model <- readRDS("output/pl2/model_production_brf.rds")
stopifnot(identical(model$xvar.names, PRED))
prob <- function(d) {
  predict.rfsrc(model, newdata = as.data.frame(d[PRED]), importance = FALSE)$predicted
}
STATIC <- setdiff(PRED, DYN)

# Polygon means of the predictors (equal cell weights, as terra's zonal mean), the
# future-minus-current change, and the argmax margin of the polygon-mean simplex.
pmean <- function(cells) cells |> group_by(ID) |> summarise(across(all_of(PRED), mean))
pnow <- pmean(cells_now)
pfut <- pmean(cells_fut)
pdel <- pfut |> mutate(across(all_of(DYN), \(v) v - pnow[[cur_column()]]))
stopifnot(identical(pnow$ID, poly$ID[order(poly$ID)]))

simplex <- function(cells) {
  P <- prob(cells)
  as_tibble(P) |> mutate(ID = cells$ID) |> group_by(ID) |> summarise(across(everything(), mean))
}
s_now <- simplex(cells_now)
s_fut <- simplex(cells_fut)
poly <- poly |>
  mutate(
    margin_now = s_now$bog - pmax(s_now$nonpeat, s_now$otherpeat),
    margin_fut = s_fut$bog - pmax(s_fut$nonpeat, s_fut$otherpeat),
    pnon_fut = s_fut$nonpeat
  )

two <- poly$group %in% c("persist", "lost")
y <- poly$group[two] == "persist"

# Standardised mean difference (persist - lost, pooled SD) and univariate AUC per
# variable, for the current value, the future value and the change.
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
write_csv(smd, file.path(OUT, "univariate_differences.csv"), append = FALSE)

# Multivariate separability: AUC of a small balanced forest that predicts persist / lost
# from each predictor set alone, under leave-block-out CV. Neighbouring polygons share
# their group (see the nearest-neighbour test below), so OOB AUC is ~1 for every set,
# static terrain included: the forest recognises places. Blocks are complete-linkage
# clusters of polygon centroids, cut at a sweep of block sizes: at 20 km static terrain
# alone still reached AUC 0.95, so the question is which sets keep their separation as
# blocks grow beyond the scale of the local clusters. gdd10 alone is the reference: the
# single strongest univariate separator, which a forest can only use as a threshold.
cent <- centroids(lyngstad) |> crds()
tree_cent <- hclust(dist(cent[two, ]), method = "complete")
BLOCK_KM <- c(20, 50, 100, 200)
blocks <- map(set_names(BLOCK_KM), \(km) cutree(tree_cent, h = km * 1000))
blocks_tbl <- imap_dfr(blocks, \(b, km) tibble(block_km = as.numeric(km), block = b, y)) |>
  count(block_km, block, y)
write_csv(blocks_tbl, file.path(OUT, "cv_blocks.csv"), append = FALSE)
sets <- list(
  gdd10_only = list(pnow["gdd10"]),
  static = list(pnow[STATIC]),
  current_climate = list(pnow[DYN]),
  future_climate = list(pfut[DYN]),
  climate_change = list(setNames(pdel[DYN], paste0("d_", DYN))),
  static_plus_future = list(pfut[PRED]),
  static_plus_current = list(pnow[PRED])
)
block_cv_auc <- function(d, block) {
  p <- numeric(nrow(d))
  for (b in unique(block)) {
    tr <- block != b
    f <- rfsrc(y ~ ., d[tr, , drop = FALSE], ntree = 500,
      case.wt = randomForestSRC:::make.wt(d$y[tr]), seed = -1)
    p[!tr] <- predict(f, d[!tr, , drop = FALSE])$predicted[, "TRUE"]
  }
  auc1(p, y)
}
sep <- imap_dfr(sets, function(s, nm) {
  d <- as.data.frame(s[[1]])[two, , drop = FALSE]
  d$y <- factor(y)
  imap_dfr(blocks, \(block, km) tibble(
    set = nm, n_var = ncol(d) - 1, block_km = as.numeric(km),
    n_blocks = n_distinct(block), block_cv_auc = block_cv_auc(d, block)
  ))
})
write_csv(sep, file.path(OUT, "separability_auc.csv"), append = FALSE)

# Spatial structure: is a polygon's nearest neighbour more often in the same group than
# chance? (Permutation of labels among the persist / lost polygons.)
cent2 <- cent[two, ]
D <- as.matrix(dist(cent2))
diag(D) <- Inf
nn <- apply(D, 1, which.min)
same_obs <- mean(y[nn] == y)
same_perm <- replicate(2000, {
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
write_csv(nn_tbl, file.path(OUT, "nearest_neighbour.csv"), append = FALSE)
saveRDS(
  list(poly = poly, pnow = pnow, pfut = pfut, pdel = pdel, cent = cent),
  file.path(OUT, "polygons.rds")
)

## 2. In what ways? Exact group-Shapley decompositions of P(bog) ####

# Off by default (~40 min): section 1 is enough to judge whether the separation is
# plausible at a high level; Shapley is not planned for the manuscript.
RUN_SHAPLEY <- FALSE
if (RUN_SHAPLEY) {

# The 32 climate predictors are strongly collinear, so per-variable attributions would
# split one signal arbitrarily between near-duplicates. Shapley values are computed
# exactly over 8 groups instead (2^8 = 256 coalitions). Interventional (marginal)
# Shapley: absent groups take the baseline's values, which breaks within-row
# correlation between groups, so coalitions can be climatically unrealistic.
GROUPS <- list(
  summer_heat = c("bio05", "bio10", "gdd0", "gdd5", "gdd10", "gsl", "gst", "ngd0", "ngd5", "ngd10"),
  winter_cold = c("bio06", "bio11", "fcf"),
  annual_temp_season = c("bio01", "bio02", "bio03", "bio04", "bio07", "bio08", "bio09"),
  precipitation = c("bio12", "bio13", "bio14", "bio15", "bio16", "bio17", "bio18", "bio19", "gsp"),
  snow = c("scd", "swe"),
  npp = "npp",
  terrain = c("elevation", "slope"),
  paleo = grep("^paleo_", PRED, value = TRUE)
)
stopifnot(setequal(unlist(GROUPS), PRED), !anyDuplicated(unlist(GROUPS)))
G <- length(GROUPS)
masks <- 0:(2^G - 1)
in_mask <- function(m) as.logical(bitwAnd(m, 2^(0:(G - 1))))
w_shap <- function(s) factorial(s) * factorial(G - s - 1) / factorial(G)

pbog <- function(d) prob(d)[, "bog"]

# v[i, m] = E_b f(x_i in the groups of m, baseline b elsewhere). `paired` takes one baseline
# row per target; otherwise every target is averaged over all rows of B.
coalition_values <- function(X, B, paired) {
  X <- as.data.frame(X[PRED])
  B <- as.data.frame(B[PRED])
  nb <- if (paired) 1 else nrow(B)
  sapply(masks, function(m) {
    cols <- unlist(GROUPS[in_mask(m)])
    D <- if (paired) B else B[rep(seq_len(nrow(B)), nrow(X)), ]
    if (length(cols)) D[cols] <- X[rep(seq_len(nrow(X)), each = nb), cols]
    rowMeans(matrix(pbog(D), nrow = nrow(X), byrow = TRUE))
  })
}
shapley_from_v <- function(v) {
  sz <- sapply(masks, \(m) sum(in_mask(m)))
  phi <- sapply(seq_len(G), function(g) {
    without <- masks[!sapply(masks, \(m) in_mask(m)[g])]
    rowSums(sapply(without, function(m) {
      w_shap(sz[m + 1]) * (v[, m + 2^(g - 1) + 1] - v[, m + 1])
    }))
  })
  colnames(phi) <- names(GROUPS)
  phi
}

set.seed(1)

# A. Population view. Polygon-mean predictor vectors under SSP1-2.6, baseline = 40 polygons
# drawn from all polygons predicted bog today. Mean phi(persist) - mean phi(lost) splits
# the gap in mean P(bog) between the groups exactly.
bgA <- pfut[sample(nrow(pfut), 40), ]
vA <- coalition_values(pfut, bgA, paired = FALSE)
phiA <- shapley_from_v(vA)
shapA <- bind_cols(poly |> select(ID, group), as_tibble(phiA),
  f_x = vA[, 2^G], f_base = vA[, 1])
write_csv(shapA, file.path(OUT, "shapley_A_population.csv"), append = FALSE)

# B. Paired view. Each persisting polygon against its nearest lost polygon, under SSP1-2.6:
# macroclimate is roughly held fixed by the pairing.
pers <- which(poly$group == "persist")
lost <- which(poly$group == "lost")
Dpl <- as.matrix(dist(rbind(cent[pers, ], cent[lost, ])))[seq_along(pers), length(pers) + seq_along(lost)]
mate <- lost[apply(Dpl, 1, which.min)]
vB <- coalition_values(pfut[pers, ], pfut[mate, ], paired = TRUE)
phiB <- shapley_from_v(vB)
shapB <- bind_cols(
  tibble(ID = poly$ID[pers], ID_lost = poly$ID[mate], dist_km = apply(Dpl, 1, min) / 1000),
  as_tibble(phiB), f_persist = vB[, 2^G], f_lost = vB[, 1]
)
write_csv(shapB, file.path(OUT, "shapley_B_paired.csv"), append = FALSE)

# C. Change view. Cell-level, each cell's SSP1-2.6 vector against its own current vector,
# averaged within polygons (exact, since the polygon value is the mean of cell values).
# Static groups do not change and so receive zero.
vC <- coalition_values(cells_fut, cells_now, paired = TRUE)
phiC <- shapley_from_v(vC)
shapC <- bind_cols(tibble(ID = cells_fut$ID), as_tibble(phiC),
  f_fut = vC[, 2^G], f_now = vC[, 1]) |>
  group_by(ID) |>
  summarise(across(everything(), mean)) |>
  left_join(poly |> select(ID, group), by = "ID")
write_csv(shapC, file.path(OUT, "shapley_C_change.csv"), append = FALSE)
}

# sessionInfo ####
sessionInfo()
