# Create the pooled 3-class modelling frame ####

# PURPOSE: Row-binds the Norway and EU blocks into the pooled 3-class training frame and writes the current/future scenario raster stacks.

# Plan section 5 step 6. Row-binds the two blocks built in pl0 into one training frame:
#
#   Norway  pl0_labelNorwayBlock.R  -> bog / otherpeat / nonpeat, dataset = "NO"
#   Europe  pl0_sampleEUabsences.R  -> otherpeat / nonpeat,       dataset = "EU"
#           Presences_EU            -> bog,                        dataset = "EU"
#
# THREE CHANGES FROM THE PREVIOUS VERSION, all of them deliberate:
#
# 1. `rf_global` is gone (plan section 1.2). The global model trains on the same 41-layer
#    stack at coarser grain, so the covariate added no predictor axis -- only EU label
#    information, through a channel redundant with bio10/gdd -- and it put the local
#    model's DI on two training sets at once, which makes the reliability map
#    uninterpretable. 43 predictors, not 44.
#
# 2. The `artype_60 >= 0.5 | presence` mask is gone. That mask deleted every cell warm
#    enough to hold no peat at all, which is precisely the warm flank the model needs in
#    order to learn where bogs stop on the warm side. artype_60 is now a LABEL source in
#    pl0_labelNorwayBlock.R, and it is dropped from the predictors here so the response
#    cannot leak into the features.
#
# 3. The response is 3-class and carries a `dataset` column. Downstream scripts that
#    tested `response == 1` / `response == 0` broke against it, which was the intent --
#    breaking loudly beats carrying a compatibility column that invites silent misuse.
#    All of pipeline 2 was converted on 2026-08-19 (plan section 5 step 8). `dataset` is
#    bookkeeping for the section 1.5 dataset-blocked comparison and must never enter a
#    model as a predictor; every downstream script excludes it explicitly.
#
# WHERE EACH BLOCK'S PREDICTORS COME FROM. Both blocks are read at 250 m grain, but only
# Norway needs a 250 m SURFACE -- it is the projection domain, and scenario_*.tif below is
# written from it. The EU block needs values at ~36k coordinates and nothing more, so it
# is point-extracted:
#
#   Norway  climate + paleo + terrain   250 m stack, pl0_collatePredictors.R
#   EU      climate + paleo             native grid, extract_native_predictors()
#           terrain                     eu_terrain_250m.tif, pl0_buildEUterrain.R
#
# Both are therefore bilinear samples of the same native ~1 km CHELSA field taken at a
# 250 m cell centre -- see the rationale on extract_native_predictors() in R/functions.R.
# This is what closes notebook open issue 2 (2026-09-14): EU rows previously came off the
# 5 km working grid, a 25x-smoothed field, while Norwegian rows came off 250 m.
#
# It replaces the unified 250 m EU+Norway stack tried on 2026-09-15, which filled the disk
# (115 GB across two scenarios, plus another 115 GB when this script copied both to
# scenario_*.tif, against 57 GB free). Nothing downstream ever wanted EU cells as a
# surface; see the header of pl0_collatePredictors.R.
#
# The NA-to-zero correction runs ONCE, on the native CHELSA grid before any
# interpolation, in prepare_native_climate() (R/functions.R), which both paths call:
# pl0_collatePredictors.R before project() for Norway, extract_native_predictors() for
# the EU. Same rule, same variables, same grid (spec diff P2).

library(tidyverse)
library(terra)
library(sf)

source("R/functions.R")
source("R/config.R")

dir.create("output/pl2", showWarnings = FALSE, recursive = TRUE)

seed <- 42
set.seed(seed)

# Future rows exist for the DI and projected-shift diagnostics, not for fitting. They must
# cover the block's own coordinates exactly, because pl2_exploreOccupancy.R joins future
# conditions onto the Norwegian bog cells by (x, y); a purely random sample would miss
# them and silently produce NAs.
n_future_sample <- 200000

record_settings(
  "R/pl2_createModelingFrame.R",
  seed = seed,
  n_future_sample = n_future_sample
)

## Predictors ####

# The Norway 250 m stack. It is both the Norwegian block's predictor source and the
# projection domain, which is why it alone is materialised as a surface.
preds_cur <- rast("output/predictors_regional_250m_Norway_current_EPSG3035.tif")
preds_fut <- rast("output/predictors_regional_250m_Norway_future_EPSG3035.tif")

# artype_60 is the Norway label source; keeping it as a predictor would leak the response.
preds_cur <- preds_cur[[!grepl("artype", names(preds_cur))]]
preds_fut <- preds_fut[[!grepl("artype", names(preds_fut))]]

feat <- names(preds_cur)
cat("Predictors:", length(feat), "\n")

# The projection domain is the land-use / water screen every training row passed (spec
# diff J2): more than 50% cropland + built-up, or more than 50% water + unmapped, is out.
# Applied here, where the scenario stacks are written, so the predictions, the DI and
# reliability layers, the scenario areas and the persistence cells all share one domain.
# The Norwegian block below is still read off the unmasked stack: its rows passed the same
# screen in pl0_labelNorwayBlock.R, so the mask removes none of them.
proj_keep <- landuse_screen_raster(preds_cur)
n_before <- sum(!is.na(values(preds_cur[["bio10"]], mat = FALSE)))
proj_cur <- mask(preds_cur, proj_keep)
proj_fut <- mask(preds_fut, proj_keep)
n_after <- sum(!is.na(values(proj_cur[["bio10"]], mat = FALSE)))
cat(sprintf(
  "Projection domain: %d of %d land cells kept by the land-use screen (%.1f%%)\n",
  n_after, n_before, 100 * n_after / n_before
))
tibble(
  quantity = c("land cells (AR50 mask)", "cells kept by land-use screen"),
  value = c(n_before, n_after)
) |>
  write_csv("output/pl2/projection_domain_summary.csv", append = FALSE)

gdal_opts <- c("COMPRESS=LZW", "TILED=YES")
writeRaster(proj_cur, "output/pl2/scenario_current.tif",
  overwrite = TRUE, gdal = gdal_opts
)
writeRaster(proj_fut, "output/pl2/scenario_future.tif",
  overwrite = TRUE, gdal = gdal_opts
)

# Milder-scenario projection stacks (FUTURE_SCENARIOS in R/config.R). Projection only: the
# frame below carries the primary scenario's future rows and nothing is fitted on any
# future climate.
for (ssp in setdiff(FUTURE_SCENARIOS, FUTURE_SCENARIO)) {
  preds_ssp <- rast(paste0(
    "output/predictors_regional_250m_Norway_future", scenario_suffix(ssp), "_EPSG3035.tif"
  ))
  writeRaster(
    mask(preds_ssp[[names(preds_cur)]], proj_keep),
    paste0("output/pl2/scenario_future", scenario_suffix(ssp), ".tif"),
    overwrite = TRUE, gdal = gdal_opts
  )
}

## Norway block ####

no_block <- read_csv("output/pl0/no_block_coords.csv", show_col_types = FALSE)

df_no <- terra::extract(preds_cur, no_block[c("x", "y")], ID = FALSE) |>
  bind_cols(no_block |> select(x, y, response, dataset)) |>
  drop_na() |>
  as_tibble()

cat("Norway rows:", nrow(df_no), "of", nrow(no_block), "after dropping incomplete\n")

# Both blocks must be read off one field: the Norwegian training coordinates, sent through
# the EU extraction path, must reproduce the stack values (spec diff D3/P2).
assert_native_matches_stack(df_no[c("x", "y")], df_no, preds_cur, scenario = "current")

## EU block ####

# Presences: one row per 250 m cell. pl0_collateEuropeanRaisedBog.R already writes one
# point per presence cell; the lookup and distinct() below only guard that.
eu_presence <- st_read(
  "data/DMraisedbog.gpkg",
  layer = "Presences_EU", quiet = TRUE
) |>
  st_coordinates() |>
  as_tibble() |>
  rename(x = X, y = Y) |>
  mutate(response = "bog", dataset = "EU")

grid_250m <- rast("output/pl0/epm_map_cat_250m.tif")
eu_presence <- eu_presence |>
  mutate(cell = cellFromXY(grid_250m, cbind(x, y))) |>
  filter(!is.na(cell)) |>
  distinct(cell, .keep_all = TRUE) |>
  select(-cell)

# The same land-use / water screen the absence pools get, on the same thresholds. It runs
# here for the EU presence ROWS and in pl0_sampleEUabsences.R for the presence COUNT that
# sets the absence budget; both call landuse_screen_keep() over the same cells, so they
# agree by construction. Norway's presences are screened upstream in
# pl0_labelNorwayBlock.R and arrive already filtered.
eu_presence <- eu_presence[
  landuse_screen_keep(eu_presence, label = "EU presence rows"),
]

eu_absence <- read_csv("output/pl0/eu_absence_coords.csv", show_col_types = FALSE) |>
  select(x, y, response, dataset)

eu_block <- bind_rows(eu_presence, eu_absence)

cat(
  "EU rows: ", nrow(eu_presence), " presences + ",
  nrow(eu_absence), " absences\n",
  sep = ""
)

# Climate and paleo off the native grid, terrain off the EU 250 m raster. The terrain
# split is not new: DTM50 is Norway-only, so EU elevation and slope have always come from
# elevatr via pl0_buildEUterrain.R, at the same 250 m and by the same aggregate-then-slope
# order.
eu_terrain <- rast("output/pl0/eu_terrain_250m.tif")

eu_predictors <- bind_cols(
  extract_native_predictors(eu_block, grid_250m, scenario = "current", label = "EU block"),
  terra::extract(eu_terrain, eu_block[c("x", "y")], ID = FALSE)
)

df_eu <- bind_cols(
  eu_block |> select(x, y, response, dataset),
  eu_predictors
) |>
  as_tibble()

# Guard: the two blocks must carry exactly the same predictor set, or the row-bind below
# silently fills one block's missing columns with NA.
missing_eu <- setdiff(feat, names(df_eu))
extra_eu <- setdiff(setdiff(names(df_eu), c("x", "y", "response", "dataset")), feat)
if (length(missing_eu) > 0 || length(extra_eu) > 0) {
  stop(
    "EU predictor mismatch. Missing: ", paste(missing_eu, collapse = ", "),
    " | unexpected: ", paste(extra_eu, collapse = ", ")
  )
}

df_eu <- df_eu |>
  select(x, y, response, dataset, all_of(feat)) |>
  drop_na()

cat("EU rows:", nrow(df_eu), "of", nrow(eu_block), "after dropping incomplete\n")

## Current scenario ####

response_levels <- RESPONSE_LEVELS # R/config.R

current <- bind_rows(df_no, df_eu) |>
  mutate(
    response = factor(response, levels = response_levels),
    dataset = factor(dataset, levels = c("NO", "EU"))
  ) |>
  select(response, dataset, all_of(feat), x, y)

stopifnot(!any(is.na(current$response)))

# Row accounting: the pooled frame holds exactly the complete rows of each block, and the
# two blocks do not share a row key (the one cell both blocks contain is distinguished by
# `dataset`, which is part of every downstream join key).
stopifnot(
  sum(current$dataset == "NO") == nrow(df_no),
  sum(current$dataset == "EU") == nrow(df_eu),
  !any(duplicated(current[, c("x", "y", "dataset", "response")]))
)

cat("\nPooled current frame:\n")
print(as.data.frame(count(current, dataset, response)))

## Future scenario ####

# Block coordinates first, so the (x, y) join downstream is exact; then a random sample of
# the wider projection domain (the screened stack), so the DI histogram still describes
# where Norway is going rather than only where the block happens to have drawn.
fut_block <- terra::extract(
  preds_fut, no_block[c("x", "y")],
  xy = TRUE, ID = FALSE
)
# Sample cells off ONE layer, then extract the stack at those coordinates. Sampling the
# full stack directly makes terra carry every layer through the rejection sampling
# that na.rm implies, which is what turns this step from seconds into many minutes.
fut_xy <- spatSample(
  proj_fut[[1]],
  size = n_future_sample, method = "random", na.rm = TRUE, xy = TRUE
) |>
  select(x, y)
fut_sample <- terra::extract(preds_fut, fut_xy, xy = TRUE, ID = FALSE)

future <- bind_rows(as_tibble(fut_block), as_tibble(fut_sample)) |>
  distinct(x, y, .keep_all = TRUE) |>
  drop_na() |>
  mutate(response = NA_character_, dataset = "NO") |>
  mutate(
    response = factor(response, levels = response_levels),
    dataset = factor(dataset, levels = c("NO", "EU"))
  ) |>
  select(response, dataset, all_of(feat), x, y)

cat("Future rows:", nrow(future),
    "( block coords +", n_future_sample, "sampled, deduplicated )\n")

# Every Norwegian bog cell must have a future row, because pl2_exploreOccupancy.R and
# pl2_evaluate.R join future conditions onto exactly those cells by (x, y). A bog cell
# with no future row would drop out of both silently.
bog_without_future <- current |>
  filter(response == "bog", dataset == "NO") |>
  select(x, y) |>
  anti_join(future, by = c("x", "y"))
stopifnot(nrow(bog_without_future) == 0)

rm(fut_block, fut_sample)
gc()

## Combine and save ####

mf <- bind_rows(current = current, future = future, .id = "scenario") |>
  mutate(scenario = factor(scenario, levels = c("current", "future")))

rm(current, future)
gc()

print(count(mf, scenario, dataset, response) |> as.data.frame())

frame_summary <- mf |>
  count(scenario, dataset, response, name = "rows")
write_csv(frame_summary, "output/pl2/modeling_frame_summary.csv", append = FALSE)

## Predictor ranges by block and scenario ####

# Written every run so a corrupt or mis-scaled layer is visible in the first table a
# reviewer opens rather than three scripts later. The gsp no-data sentinel (4.29e8 mm in
# 8,987 training rows, notebook 2026-09-12) would have shown here as a q99 in the hundreds
# of millions on the first run. The check warns when a predictor's Norwegian and European
# CURRENT ranges do not overlap at all: the two blocks share a climate source, so disjoint
# ranges mean a units or scaling fault in one of them, never a real contrast.
predictor_ranges <- mf |>
  group_by(scenario, dataset) |>
  summarise(
    n = n(),
    across(
      all_of(feat),
      list(
        min = ~ min(.x), q01 = ~ unname(quantile(.x, 0.01)), median = ~ median(.x),
        q99 = ~ unname(quantile(.x, 0.99)), max = ~ max(.x)
      ),
      .names = "{.col}__{.fn}"
    ),
    .groups = "drop"
  ) |>
  pivot_longer(
    -c(scenario, dataset, n),
    names_to = c("predictor", "stat"), names_sep = "__"
  ) |>
  pivot_wider(names_from = stat, values_from = value) |>
  arrange(predictor, scenario, dataset)
write_csv(
  predictor_ranges, "output/pl2/modeling_frame_predictor_ranges.csv", append = FALSE
)

cat("\nPredictor ranges, current scenario, by block:\n")
predictor_ranges |>
  filter(scenario == "current") |>
  transmute(
    predictor, dataset,
    min = signif(min, 4), median = signif(median, 4), max = signif(max, 4)
  ) |>
  as.data.frame() |>
  print(row.names = FALSE)

disjoint <- predictor_ranges |>
  filter(scenario == "current") |>
  select(predictor, dataset, min, max) |>
  pivot_wider(names_from = dataset, values_from = c(min, max)) |>
  filter(max_NO < min_EU | max_EU < min_NO)
if (nrow(disjoint) > 0) {
  warning(
    "Norwegian and European current ranges do not overlap for: ",
    paste(disjoint$predictor, collapse = ", ")
  )
} else {
  cat("\nNorwegian and European current ranges overlap for every predictor\n")
}

# The response must be exactly the three classes, all present in the training rows, and
# absent from the projection rows.
stopifnot(
  setequal(unique(mf$response[mf$scenario == "current"]), RESPONSE_LEVELS),
  all(is.na(mf$response[mf$scenario != "current"]))
)
write_csv(mf, "output/pl2/modeling_frame_regional.csv", append = FALSE)

cat(
  "\nWrote output/pl2/modeling_frame_regional.csv (", nrow(mf), "rows,",
  length(feat), "predictors )\n"
)

# sessionInfo ####

sessioninfo::session_info()
