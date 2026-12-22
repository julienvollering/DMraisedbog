# Map reliability over the projection domain ####

# PURPOSE: Computes, for every projection cell, its dissimilarity index on the frozen ruler, its bio10 offset beyond the warmest training raised bog, and the area-of-applicability mask.

# pl2_predict.R says WHAT the model predicts at each cell; this says how far each cell is
# from what the model learned from, on two scales: DI, the multivariate distance the area of
# applicability is defined on, and the signed bio10 offset, which says in degrees how much
# warmer (or colder) the cell is than the warmest raised bog in the training data. The
# offset's origin is `axis_ref_production` from error_profiles.rds, so map offsets and
# cross-validation offsets share it.
#
# NO SKILL LAYERS (plan_skillRevision.md F3, JV 2026-12-22). Until then this script read
# cross-validated recall and false-positive rate onto the map. The patterns in Fig 4 are not
# strong enough to present geographically: a reader looks up a bog's bio10 (offset + the
# reference) and reads its likely skill off Fig 4. Past the area-of-applicability threshold
# the honest statement is "no estimate".

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(sf)
library(terra)

source("R/functions.R")
source("R/config.R")

## Configuration ####

SCENARIOS <- c(current = "output/pl2/scenario_current.tif",
               future = "output/pl2/scenario_future.tif")
# The milder scenario(s) are named "future_<ssp>", after the primary's "future".
for (ssp in setdiff(FUTURE_SCENARIOS, FUTURE_SCENARIO)) {
  SCENARIOS[paste0("future", scenario_suffix(ssp))] <-
    paste0("output/pl2/scenario_future", scenario_suffix(ssp), ".tif")
}

LAYERS <- c("DI", "offset", "aoa")

# The scenarios are independent and nearly all the time is the nearest-neighbour search, so
# each runs in its own process, leaving a core free. The numbers do not depend on it.
N_WORKERS <- max(1, min(length(SCENARIOS), parallel::detectCores(logical = FALSE) - 1))

## Inputs ####

# The profiles must postdate the predictions they were fitted on, and those the frame they
# were scored on; a mask cut at a stale threshold is the failure this guards against.
assert_fresher(
  "output/pl2/error_profiles.rds",
  "output/pl2/predictions_cv_topfeature.csv"
)
assert_fresher(
  "output/pl2/predictions_cv_topfeature.csv",
  "output/pl2/modeling_frame_regional_partitioned_topfeature.csv"
)
assert_fresher(
  "output/pl2/di_ruler_production.rds",
  "output/pl2/weights_feature_data_partitioning.csv"
)

ruler <- readRDS("output/pl2/di_ruler_production.rds")
profiles_obj <- readRDS("output/pl2/error_profiles.rds")

aoa_threshold <- profiles_obj$aoa_threshold
mn <- ruler$metric_names

# The offset axis, frozen upstream. The axis feature must be one of the ruler variables,
# otherwise the per-block scenario subset read below would not carry it.
axis_feature <- profiles_obj$axis_feature
axis_ref <- profiles_obj$axis_ref_production
stopifnot(
  profiles_obj$axis == "offset", profiles_obj$offset_ref == "edge", axis_feature %in% mn,
  is.finite(axis_ref), is.finite(aoa_threshold)
)

mf <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE)
train <- mf |> filter(scenario == "current")

cat("Metric variables:", length(mn), "\n")
cat("Training rows:", nrow(train), "\n")
cat("AOA threshold (DI):", round(aoa_threshold, 4), "\n")
cat("Offset axis:", axis_feature, "offset from the", profiles_obj$offset_ref,
    "training bog, reference", round(axis_ref, 3), "\n\n")

## Reference matrix ####

# The training set in the ruler's own space: standardised on the frozen centre/scale, then
# multiplied by the frozen weights. Every distance below is measured against this.
apply_ruler <- function(m) {
  sweep(
    scale(m, center = ruler$scaling$center[mn], scale = ruler$scaling$scale[mn]),
    2, pmax(ruler$weights[mn], 0), "*"
  )
}

train_ruled <- apply_ruler(as.matrix(train[, mn]))

record_settings(
  "R/pl2_mapReliability.R",
  layers = LAYERS,
  aoa_threshold = aoa_threshold,
  aoa_arm = profiles_obj$aoa_arm,
  offset_ref = profiles_obj$offset_ref
)

## Per-scenario reliability ####

# Processed in raster blocks rather than all at once: the projection grid holds ~5.3M
# non-NA cells and pulling 32 layers for all of them would need well over a gigabyte of
# doubles at once, for no gain.
map_scenario <- function(name) {
  path <- SCENARIOS[[name]]
  r <- rast(path)
  stopifnot(all(mn %in% names(r)))
  rsub <- r[[mn]]

  out <- rast(r[[1]], nlyrs = length(LAYERS))
  names(out) <- LAYERS

  out_path <- sprintf("output/pl2/reliability_%s.tif", name)
  b <- blocks(rsub)
  readStart(rsub)
  on.exit(readStop(rsub), add = TRUE)
  writeStart(out, out_path, overwrite = TRUE, datatype = "FLT4S")

  t0 <- Sys.time()
  for (i in seq_len(b$n)) {
    v <- readValues(rsub, b$row[i], b$nrows[i], 1, ncol(rsub), mat = TRUE)
    colnames(v) <- mn

    di <- rep(NA_real_, nrow(v))
    ok <- stats::complete.cases(v)
    if (any(ok)) {
      di[ok] <- FNN::get.knnx(
        train_ruled, apply_ruler(v[ok, , drop = FALSE]),
        k = 1, algorithm = "kd_tree"
      )$nn.dist[, 1] / ruler$train_avg_dist
    }

    # NA propagates from `v`, so cells outside the land mask stay NA in every layer.
    off <- v[, axis_feature] - axis_ref
    off[!ok] <- NA_real_
    block_out <- cbind(DI = di, offset = off, aoa = as.numeric(di <= aoa_threshold))
    writeValues(out, block_out, b$row[i], b$nrows[i])
  }
  writeStop(out)

  # A SpatRaster does not survive the trip between processes; its path does.
  list(path = out_path, minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
}

cl <- parallel::makePSOCKcluster(N_WORKERS)
# memmax (GB) sizes each worker's raster blocks: without it every worker would plan its
# blocks as if it had the machine's free memory to itself.
parallel::clusterEvalQ(cl, {
  suppressMessages(library(terra))
  terraOptions(memmax = 2)
}) |> invisible()
parallel::clusterExport(cl, c("SCENARIOS", "LAYERS", "mn", "ruler", "apply_ruler", "train_ruled",
                              "axis_feature", "axis_ref", "aoa_threshold"),
                        envir = environment())
done <- tryCatch(
  parallel::parLapplyLB(cl, names(SCENARIOS), map_scenario),
  finally = parallel::stopCluster(cl)
)
names(done) <- names(SCENARIOS)
iwalk(done, ~ cat(sprintf("%s: %.1f min -> %s\n", .y, .x$minutes, .x$path)))
maps <- map(done, ~ rast(.x$path))

## Summaries ####

summarise_scenario <- function(r, name) {
  di <- values(r[["DI"]])
  di <- di[!is.na(di)]
  off <- values(r[["offset"]])
  off <- off[!is.na(off)]
  tibble(
    scenario = name,
    n_cells = length(di),
    DI_median = median(di),
    DI_q90 = quantile(di, 0.90),
    DI_max = max(di),
    pct_outside_aoa = 100 * mean(di > aoa_threshold),
    offset_median = median(off),
    offset_q90 = quantile(off, 0.90),
    offset_max = max(off),
    pct_beyond_edge = 100 * mean(off > 0)
  )
}

summary_tbl <- imap_dfr(maps, ~ summarise_scenario(.x, .y))
cat("\nReliability summary:\n")
print(as.data.frame(summary_tbl), row.names = FALSE, digits = 3)
write_csv(summary_tbl, "output/pl2/reliability_summary.csv", append = FALSE)

# The comparison that matters is not the level but the SHIFT: how much further the future
# domain sits from the training bogs than the present one does, on one axis.
shift <- function(col) {
  round(summary_tbl[[col]][summary_tbl$scenario == "future"] -
          summary_tbl[[col]][summary_tbl$scenario == "current"], 4)
}
cat("\nShift, current -> future: median DI", shift("DI_median"),
    "| median offset", shift("offset_median"), "C\n")

## Reliability at the Lyngstad bogs ####

# The deliverable is about known raised bogs, so report the layers where they are rather
# than only over the whole grid.
lyngstad <- st_read("data/DMraisedbog.gpkg", layer = "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(3035) |>
  vect()

lyng_tbl <- imap_dfr(maps, function(r, name) {
  z <- terra::extract(r, lyngstad, fun = mean, na.rm = TRUE)
  tibble(
    scenario = name,
    n_polygons = sum(!is.na(z$DI)),
    DI_median = median(z$DI, na.rm = TRUE),
    pct_outside_aoa = 100 * mean(z$DI > aoa_threshold, na.rm = TRUE),
    offset_median = median(z$offset, na.rm = TRUE),
    offset_q90 = quantile(z$offset, 0.90, na.rm = TRUE),
    pct_beyond_edge = 100 * mean(z$offset > 0, na.rm = TRUE)
  )
})

cat("\nAt the Lyngstad raised bogs:\n")
print(as.data.frame(lyng_tbl), row.names = FALSE, digits = 3)
write_csv(lyng_tbl, "output/pl2/reliability_at_lyngstad.csv", append = FALSE)

## Figures ####

for (nm in names(maps)) {
  plot(maps[[nm]][["DI"]], main = paste("Dissimilarity index —", nm))
  plot(maps[[nm]][["offset"]], main = paste("bio10 offset beyond the warmest training bog (C) —", nm))
  plot(maps[[nm]][["aoa"]], main = paste("Inside area of applicability —", nm))
}

png("output/pl2/reliability_di_future.png", width = 900, height = 900, res = 120)
plot(maps[["future"]][["DI"]], main = "Dissimilarity index, future")
dev.off()

png("output/pl2/reliability_offset_future.png", width = 900, height = 900, res = 120)
plot(maps[["future"]][["offset"]], main = "bio10 offset beyond the warmest training bog (C), future")
dev.off()

# The expected-recall map of the superseded version (F3), so nothing mistakes it for current.
if (file.exists("output/pl2/reliability_recall_future.png")) {
  file.remove("output/pl2/reliability_recall_future.png")
}

cat("\nWrote reliability rasters, summaries and figures to output/pl2/\n")

# sessionInfo ####

sessioninfo::session_info()
