# Where the future goes, and what is observed there ####

# PURPOSE: Design-weighted bog prevalence, per data block, across the climate space the future Norwegian bog cells move into, and where the warm evidence lies.

# REPORTED IN: Methods, "A model-free description of climate occupancy"; Results, "Where the
# future takes today's raised bogs"; fig-occupancy (B-C, SSP3-7.0 only); S4 Table (both scenarios,
# occupancy_grid.csv); the SSP1-2.6 numbers in Results (occupancy_future_bog_cells.csv); the
# one-degree-square counts in Results (occupancy_warm_evidence_cells.csv). fig-occupancy (A) and the
# SSP3-7.0 numbers come from the modelling frame in ms/make_figures.R, not from here.
# Not reported: the bio12 grid at the end, tagged there.

# A model-free companion to the reliability analysis. `pl2_fitErrorProfiles.R` asks how well
# the CLASSIFIER performs along the temperature gradient; this asks what the DATA say about
# the climates the projection moves into: design-weighted bog prevalence across a climate
# grid, per data block, with the future bog cells' position on that same grid.
#
# WHY PREVALENCE IS DESIGN-WEIGHTED AND PER BLOCK (spec diff P3, decided 2026-12-07). The
# absences are drawn at the same count in every 1 degree bio10 stratum (water-filling,
# draw_stratified_absences() in R/functions.R), so the share of the landscape drawn varies
# 40-100-fold along bio10. Raw n_bog / n_train across bio10 bands therefore reads the
# sampling design, not the landscape: on the 2026-09 frame the EU wet column fell 16-fold
# from 16-18 to > 18 degrees as sampled, but 1.3-fold once each absence carried its
# inverse sampling fraction. Each absence is weighted by available / drawn for its block,
# class and stratum (the allocation tables the draw wrote; Horvitz-Thompson); bog cells are
# a census and weigh 1. The weights correct the bio10 stratification only, and only within
# a block: the two blocks have different presence sources (Lyngstad mapping vs Natura 2000
# sites) and different absence pools, so their prevalences are not on one scale and a
# pooled cell, or a contrast across blocks, has no design meaning. The sampled prevalence
# is kept beside the weighted one for comparison.
#
# WHY THESE TWO AXES. bio10 is the axis the projection travels and the one the absences were
# stratified on. The other strongly shifting predictors are mostly temperature or
# degree-day measures collinear with it, so a grid of them would be nearly one-dimensional.
# The second axis is growing-season precipitation (gsp) because raised bogs are fed by
# precipitation alone: a warm and dry analogue would say little about a warm and wet future.
# gsp is NOT constant between scenarios: it rises by about 1 SD over the Norwegian training
# cells under SSP3-7.0 (Results), because the growing season lengthens. The grid therefore
# reads temperature within a moisture band, after placing the future cells on both axes.
#
# The `dataset` split in the occupancy table is not decoration: the warm-and-wet evidence
# is almost entirely European, and a reader should see that rather than infer it.

library(readr)
library(dplyr)
library(tidyr)
library(sf)
library(terra)

source("R/config.R")

## Configuration ####

# Fixed, interpretable breaks rather than quantiles: this table is meant to be
# read directly, and the bands are chosen to bracket where the future cells land.
TEMP_VAR <- "bio10"
TEMP_BREAKS <- c(-Inf, 14, 16, 18, Inf)
MOIST_VAR <- "gsp"
MOIST_BREAKS <- c(-Inf, 500, 650, Inf)

record_settings(
  "R/pl2_exploreOccupancy.R",
  temp_var = TEMP_VAR,
  temp_breaks = TEMP_BREAKS,
  moist_var = MOIST_VAR,
  moist_breaks = MOIST_BREAKS,
  scenarios = FUTURE_SCENARIOS,
  prevalence = "design-weighted (available / drawn per block x class x bio10 stratum), per block"
)

## Inputs ####

mf <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE)
train <- mf |>
  filter(scenario == "current") |>
  mutate(response = factor(response, levels = RESPONSE_LEVELS))
future <- mf |> filter(scenario == "future")

# The future bog cells: the cells that are bog TODAY, carried forward under the scenario.
# This is a persistence comparison, so it must be the same cells, not a resample.
bog_xy <- train |> filter(response == "bog", dataset == "NO") |> select(x, y)
future_bog <- bog_xy |> inner_join(future, by = c("x", "y"))

cat("Current training rows:", nrow(train), "\n")
print(count(train, dataset, response))
cat("\nNorwegian bog cells carried to the future scenario:", nrow(future_bog), "\n\n")

# The modelling frame holds the primary scenario (SSP3-7.0) only, so the milder one is read from
# its 250 m predictor stack at the same cells.
climate_at_bogs <- function(ssp) {
  r <- rast(paste0(
    "output/predictors_regional_250m_Norway_future", scenario_suffix(ssp), "_EPSG3035.tif"
  ))[[c(TEMP_VAR, MOIST_VAR)]]
  bind_cols(bog_xy, as_tibble(terra::extract(r, as.matrix(bog_xy))))
}
future_bog_mild <- climate_at_bogs(MILD_SCENARIO)
# GUARD: every cell has a plausible climate, and the same extraction from the primary scenario's
# stack returns the modelling frame's values, so the two scenarios are read alike.
primary_check <- climate_at_bogs(FUTURE_SCENARIO) |>
  inner_join(future_bog, by = c("x", "y"), suffix = c("", "_frame"))
stopifnot(
  !anyNA(future_bog_mild),
  nrow(future_bog) == nrow(bog_xy),
  nrow(primary_check) == nrow(bog_xy),
  max(future_bog_mild[[MOIST_VAR]]) < MAX_PLAUSIBLE[[MOIST_VAR]],
  isTRUE(all.equal(primary_check[[TEMP_VAR]], primary_check[[paste0(TEMP_VAR, "_frame")]],
    tolerance = 1e-6)),
  isTRUE(all.equal(primary_check[[MOIST_VAR]], primary_check[[paste0(MOIST_VAR, "_frame")]],
    tolerance = 1e-6))
)

# One row per Norwegian raised-bog cell and scenario, for the numbers in the text.
bog_cells <- bind_rows(
  train |> filter(response == "bog", dataset == "NO") |> mutate(scenario = "current"),
  future_bog_mild |> mutate(scenario = MILD_SCENARIO),
  future_bog |> mutate(scenario = FUTURE_SCENARIO)
) |>
  select(scenario, x, y, all_of(c(TEMP_VAR, MOIST_VAR)))
write_csv(bog_cells, "output/pl2/occupancy_future_bog_cells.csv", append = FALSE)

bog_max <- c(
  NO = max(train[[TEMP_VAR]][train$response == "bog" & train$dataset == "NO"]),
  pooled = max(train[[TEMP_VAR]][train$response == "bog"])
)
cat("Norwegian raised-bog cells, by scenario (bio10 in degC, gsp in mm; shares in %):\n")
bog_cells |>
  group_by(scenario) |>
  summarise(
    bio10_median = round(median(.data[[TEMP_VAR]]), 1),
    gsp_median = round(median(.data[[MOIST_VAR]])),
    warmer_than_any_NO_bog = round(100 * mean(.data[[TEMP_VAR]] > bog_max[["NO"]]), 1),
    warmer_than_any_training_bog = round(100 * mean(.data[[TEMP_VAR]] > bog_max[["pooled"]]), 1)
  ) |>
  as.data.frame() |>
  print(row.names = FALSE)

## Design-weighted bog prevalence in the climate space the future moves into ####

band <- function(d) {
  d |>
    mutate(
      temp_band = cut(.data[[TEMP_VAR]], TEMP_BREAKS,
        labels = c("<14", "14-16", "16-18", ">18")
      ),
      moist_band = cut(.data[[MOIST_VAR]], MOIST_BREAKS,
        labels = c("dry <500", "mid 500-650", "wet >650")
      )
    )
}

### Design weights ####

# One weight per absence: available / drawn in its block, class and 1 degree bio10 stratum,
# from the allocation tables the absence draw wrote. The stratum is the one the draw
# recorded for the row (joined by block and coordinates), not re-derived from the frame's
# bio10, so a value on a stratum boundary cannot move a row into a stratum it was not drawn
# from.
alloc <- bind_rows(
  EU = read_csv("output/pl0/eu_absence_allocation.csv", show_col_types = FALSE),
  NO = read_csv("output/pl0/no_absence_allocation.csv", show_col_types = FALSE),
  .id = "dataset"
)
design_w <- alloc |>
  filter(drawn > 0) |>
  transmute(dataset, response, stratum, w = available / drawn)

drawn_stratum <- bind_rows(
  read_csv("output/pl0/no_block_coords.csv", show_col_types = FALSE) |>
    filter(response != "bog") |>
    transmute(dataset = "NO", x, y, response, stratum),
  read_csv("output/pl0/eu_absence_coords.csv", show_col_types = FALSE) |>
    transmute(dataset = "EU", x, y, response, stratum)
)
stopifnot(!anyDuplicated(drawn_stratum[c("dataset", "x", "y")]))

train_w <- train |>
  mutate(response = as.character(response)) |>
  left_join(drawn_stratum, by = c("dataset", "x", "y", "response")) |>
  left_join(design_w, by = c("dataset", "response", "stratum")) |>
  mutate(w = if_else(response == "bog", 1, w))

no_weight <- train_w |> filter(is.na(w))
if (nrow(no_weight) > 0) {
  print(count(no_weight, dataset, response, stratum))
  stop(nrow(no_weight), " absences have no design weight (not found in the block's ",
       "coordinate file, or in a stratum the draw took nothing from)")
}

cat("\nSampling fraction (drawn / available) by block and class, range over strata:\n")
alloc |>
  filter(drawn > 0) |>
  group_by(dataset, response) |>
  summarise(
    strata = n(),
    min_pct = signif(100 * min(drawn / available), 2),
    max_pct = signif(100 * max(drawn / available), 2),
    .groups = "drop"
  ) |>
  as.data.frame() |>
  print(row.names = FALSE)

### Occupancy grid, per block ####

train_b <- band(train_w)
future_b <- band(future_bog)

future_share <- future_b |>
  count(temp_band, moist_band, name = "n_future_bog") |>
  mutate(pct_future_bog = 100 * n_future_bog / sum(n_future_bog))
future_share_mild <- band(future_bog_mild) |>
  count(temp_band, moist_band, name = "n_future_bog_ssp126") |>
  mutate(pct_future_bog_ssp126 = 100 * n_future_bog_ssp126 / sum(n_future_bog_ssp126))

# Prevalence per block and band. `prevalence` is the design-weighted share of landscape
# cells that are bog; `prevalence_sampled` is n_bog / n_train as drawn, kept for comparison
# only. The future columns describe the band, not the block, and repeat in each block: without a
# suffix they are SSP3-7.0 (as in every other file), with `_ssp126` SSP1-2.6.
occupancy_by_block <- function(d) {
  d |>
    group_by(dataset, temp_band, moist_band) |>
    summarise(
      n_train = n(),
      n_bog = sum(response == "bog"),
      n_absence = sum(response != "bog"),
      w_absence = sum(w[response != "bog"]),
      .groups = "drop"
    ) |>
    mutate(
      prevalence = n_bog / (n_bog + w_absence),
      prevalence_sampled = n_bog / n_train
    )
}

occupancy <- occupancy_by_block(train_b) |>
  left_join(future_share, by = c("temp_band", "moist_band")) |>
  left_join(future_share_mild, by = c("temp_band", "moist_band")) |>
  replace_na(list(
    n_future_bog = 0L, pct_future_bog = 0,
    n_future_bog_ssp126 = 0L, pct_future_bog_ssp126 = 0
  )) |>
  arrange(dataset, moist_band, temp_band)
# GUARD: every future cell lands in a band that both the grid and each block hold.
occupancy |>
  group_by(dataset) |>
  summarise(harsh = sum(n_future_bog), mild = sum(n_future_bog_ssp126)) |>
  filter(dataset == "EU") |>
  (\(d) stopifnot(d$harsh == nrow(bog_xy), d$mild == nrow(bog_xy)))()

cat("\n=== Occupancy:", TEMP_VAR, "x", MOIST_VAR, "per block, design-weighted ===\n")
occupancy |>
  mutate(
    prevalence_pct = signif(100 * prevalence, 3),
    sampled_pct = round(100 * prevalence_sampled, 2),
    pct_future_bog = round(pct_future_bog, 1),
    pct_future_bog_ssp126 = round(pct_future_bog_ssp126, 1)
  ) |>
  select(dataset, temp_band, moist_band, n_train, n_bog, prevalence_pct, sampled_pct,
         pct_future_bog, pct_future_bog_ssp126) |>
  as.data.frame() |>
  print(row.names = FALSE)

write_csv(occupancy, "output/pl2/occupancy_grid.csv", append = FALSE)

# The headline reading: hold moisture constant in the wet band and walk up temperature,
# within each block. The ratio of adjacent bands is read within a block only.
cat("\nWithin the wet band, prevalence against temperature, per block:\n")
occupancy |>
  filter(moist_band == "wet >650") |>
  group_by(dataset) |>
  mutate(ratio_to_previous_band = signif(lag(prevalence) / prevalence, 3)) |>
  ungroup() |>
  transmute(
    dataset, temp_band, n_train, n_bog,
    prevalence_pct = signif(100 * prevalence, 3),
    sampled_pct = round(100 * prevalence_sampled, 2),
    ratio_to_previous_band,
    pct_future_bog_here = round(pct_future_bog, 1)
  ) |>
  as.data.frame() |>
  print(row.names = FALSE)

## How independent is the warm evidence, really? ####

# The occupancy table's authority comes from its counts, so the counts have to be honest
# about autocorrelation. At 250 m resolution, thousands of cells drawn from a few
# landscapes are not thousands of observations, and the warm band is the cell the whole
# argument leans on. This reports where those cells actually are.

warm <- train |> filter(.data[[TEMP_VAR]] > 18)

warm_ll <- warm |>
  st_as_sf(coords = c("x", "y"), crs = 3035) |>
  st_transform(4326) |>
  st_coordinates()

warm <- warm |>
  mutate(
    lon = warm_ll[, 1], lat = warm_ll[, 2],
    grid_lon = floor(lon), grid_lat = floor(lat)
  )

cells <- warm |>
  count(grid_lon, grid_lat, sort = TRUE) |>
  mutate(share = n / sum(n), cumshare = cumsum(share))

cat("\n=== Spatial concentration of the warm (", TEMP_VAR, "> 18 ) evidence ===\n")
cat("cells:", nrow(warm), "| bog:", sum(warm$response == "bog"),
    "| distinct 1-degree squares:", nrow(cells), "\n")
cat("longitude range:", round(range(warm$lon), 1),
    "| latitude range:", round(range(warm$lat), 1), "\n")
cat("share in the top 1 / 3 / 10 squares:",
    paste(round(100 * cells$cumshare[c(1, min(3, nrow(cells)), min(10, nrow(cells)))], 1),
          collapse = " / "), "%\n\n")
print(as.data.frame(head(cells, 8)), row.names = FALSE, digits = 3)

cat("\nElevation of the warm cells (m):\n")
print(round(quantile(warm$elevation, c(0, .25, .5, .75, 1))))

cat(paste0(
  "\nCAVEAT TO CARRY WITH THE OCCUPANCY TABLE: these cells come from a narrow southern\n",
  "arc (Massif Central, Jura, Alpine foothills, Bohemian belt) at 45-49 N, whereas the\n",
  "future Norwegian bogs sit at 58-66 N. Matching on ", TEMP_VAR, " and ", MOIST_VAR,
  " does not match\n",
  "photoperiod or continentality, and for Sphagnum systems growing-season light and\n",
  "evaporative demand are not incidental. Effective sample size is far below the raw n.\n"
))

# ms/make_figures.R draws these cells on a map with place names (ms/checks/), for the authors.
write_csv(cells, "output/pl2/occupancy_warm_evidence_cells.csv", append = FALSE)

## Robustness: the same grid on annual precipitation ####

# NOT REPORTED: kept as a check that the pattern in S4 Table does not hang on gsp.

# bio12 shifts far less than gsp between the scenarios (about 0.2 against 1.0 SD), so it is
# the natural check that the pattern is about moisture rather than this one variable.
occ_bio12 <- train_w |>
  mutate(
    temp_band = cut(.data[[TEMP_VAR]], TEMP_BREAKS,
      labels = c("<14", "14-16", "16-18", ">18")
    ),
    moist_band = cut(bio12, c(-Inf, 700, 1100, Inf),
      labels = c("dry <700", "mid 700-1100", "wet >1100")
    )
  ) |>
  occupancy_by_block()

cat("\n=== Robustness check: same grid using bio12 (annual precipitation) ===\n")
print(as.data.frame(occ_bio12), row.names = FALSE)
write_csv(occ_bio12, "output/pl2/occupancy_grid_bio12.csv", append = FALSE)

# sessionInfo ####

sessioninfo::session_info()
