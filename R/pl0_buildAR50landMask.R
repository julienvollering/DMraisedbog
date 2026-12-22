# Build the Norway land mask from AR50 ####

# PURPOSE: Rasterises the AR50 land classes to the 250 m Norway grid as the land mask that bounds the Norway predictor stack and the projection domain.

# REPORTED IN: S1 Text, "Projection domain".

# Restored as a pipeline step on 2026-12 (spec diff J6). The mask had been written by an
# earlier version of the predictor script (git aeac937, 2025-09; file on disk from
# 2025-11-23), from seven 50 m AR50 class indicator rasters made in QGIS
# (output/ar50_artype_layers/, artype 10, 20, 30, 50, 60, 70, 81), averaged 5 x 5 to
# 250 m: a 250 m cell was land if any of its 25 50 m cells held a land class. Only the
# artype 60 layer is still on disk, so the land indicator is rebuilt here from the AR50
# polygons on the same 50 m grid, then reduced the same way:
#
#   land  = AR50 polygons except artype 82 (sea) and 99 (not mapped)
#   50 m  = cell centre inside a land polygon (the rasterize default, as in QGIS)
#   250 m = land if any of the 25 50 m cells is land; 0 = land, NA = not land
#
# The 50 m grid is the one the artype 60 layer is on: EPSG:3035, origin (0, 0), the same
# extent as the 250 m Norway template in pl0_collatePredictors.R, so 5 x 5 blocks nest
# exactly in 250 m cells.
#
# ACCEPTANCE: the mask defines the projection domain and
# masks every Norway predictor, so a rebuild must not change it silently. The result is
# written to a temporary file first; an existing mask is replaced only if the two agree
# cell for cell. Set allow_change <- TRUE to replace it anyway, deliberately.

library(terra)

source("R/config.R")

allow_change <- FALSE

ar50_gdb <- "data/0000_25833_ar50_gdb.gdb"
nonland_artype <- c(82, 99)
grid_50m_path <- "output/ar50_artype_layers/ar50_50m_EPSG3035_artype60.tif"
mask_path <- "output/ar50_250m_land_EPSG3035.tif"

record_settings(
  "R/pl0_buildAR50landMask.R",
  ar50_nonland_artype = nonland_artype,
  rasterize_res_m = 50,
  land_rule_250m = "any of 25 50 m cells land"
)

## 50 m land indicator ####

grid_50m <- rast(grid_50m_path)
stopifnot(all(res(grid_50m) == 50), all(origin(grid_50m) == 0))

land_poly <- vect(
  ar50_gdb,
  query = paste0("SELECT artype FROM ar50 WHERE artype NOT IN (", paste(nonland_artype, collapse = ", "), ")")
) |>
  project("EPSG:3035")
cat("AR50 land polygons:", nrow(land_poly), "\n")

land_50m <- rasterize(land_poly, rast(grid_50m), field = 1, background = 0, touches = FALSE)
rm(land_poly)
gc()

## 250 m mask ####

land_mask <- aggregate(land_50m, fact = 5, fun = "max")
land_mask <- ifel(land_mask > 0, 0, NA)
names(land_mask) <- "land_mask"

tmp_path <- tempfile(fileext = ".tif")
writeRaster(land_mask, tmp_path, datatype = "INT1U", gdal = c("COMPRESS=LZW", "TILED=YES"))
land_mask <- rast(tmp_path)
cat("Land cells at 250 m:", as.numeric(global(land_mask, "notNA")), "\n")

## Acceptance against the existing mask ####

if (file.exists(mask_path)) {
  old <- rast(mask_path)
  stopifnot(compareGeom(land_mask, old))
  differ <- xor(is.na(land_mask), is.na(old))
  n_differ <- as.numeric(global(differ, "sum"))
  n_gained <- as.numeric(global(!is.na(land_mask) & is.na(old), "sum"))
  cat(
    "Against the existing mask: cells that differ", n_differ,
    "(land only in the rebuild:", n_gained, "; land only in the existing mask:", n_differ - n_gained, ")\n"
  )
  if (n_differ > 0 && !allow_change) {
    stop(
      "The rebuilt land mask differs from ", mask_path, " in ", n_differ, " cells; ",
      "the existing file is kept. Inspect, then set allow_change <- TRUE to replace it."
    )
  }
}

file.copy(tmp_path, mask_path, overwrite = TRUE)
cat("Wrote", mask_path, "\n")

# sessionInfo ####

sessioninfo::session_info()
