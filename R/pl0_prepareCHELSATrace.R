# Derive paleoclimate predictors from CHELSA-TraCE21k ####

# PURPOSE: Turns the 21k-year TraCE series into the paleo_* predictors, chiefly time since deglaciation and long-run temperature/precipitation summaries.

# REPORTED IN: Methods, "Predictors"; S1 Table; S1 Text, "Predictor extraction". The
# deglaciation age is also used in S2 Text, "Deglaciation".

library(tidyverse)
library(terra)
library(sf)

source("R/config.R")

# Objective: derive the nine paleo_* predictors on the native CHELSA-TraCE21k grid
# (~1 km, EPSG:4326), cropped to the European extent:
# - paleo_years_icefreeland: years since deglaciation (Stroeven et al. 2016, below)
# - mean and sum of bio01 (degC) and bio12 over the ice-free period, i.e. over the
#   TraCE slices no older than the cell's deglaciation
# - mean and sum of bio01 and bio12 over all slices, 16 ka to present
#
# WHY DEGLACIATION COMES FROM TWO ICE-SHEET RECONSTRUCTIONS, NOT FROM TraCE. CHELSA-TraCE21k
# encodes ice only as glz, the surface elevation of the glaciers, interpolated from
# ICE-6G (~1 degree). Karger et al. (2023, p. 448) call a cell glaciated where glz lies
# above the terrain, but at 1 km that comparison follows today's topography: summits
# stand above the smooth ice surface and count as ice-free from 16 ka, valleys stay
# under it until late. The first version of this script went further astray and read glz
# as an ice thickness (glz <= 10 m), which coded 45% of Norwegian land as glaciated today
# and gave two thirds of Norwegian absences 0 years and 0 K (spec diff P1,
# review/specdiff_report.md). The mechanism the predictor stands for is the time the
# ground has been free for peat to form, which is set by the passage of the ice margin.
# Stroeven et al. (2016, Quat. Sci. Rev. 147:91-121) map that margin from landforms and
# dates as isochrones every 1 ka from 22 to 13 ka, at 12.7 ka, and every 0.1 ka from
# 11.6 to 9.7 ka; Karger et al. validate CHELSA-TraCE21k against the same lines.
# Data: data/Stroeven2016/ (Elsevier supplementary mmc2.zip, licence CC BY-NC-ND 4.0:
# analysis only, do not redistribute derived layers).
# The Alps lie outside the Fennoscandian Ice Sheet but were glaciated too, and the TraCE
# rule does still worse there (1 degree ice against Alpine relief; checked 2026-12-07:
# Spearman 0.32 with the simulation below, 23% of glaciated rows given Holocene ages).
# For the Alpine ice field the age comes from the reference simulation of Seguinot et al.
# (2018, The Cryosphere 12:3265; 1 km, EPICA forcing, palaeo-precipitation reduction):
# its deglaciation age inside its 29-14 ka glaciated footprint. Data: data/Seguinot2018/
# (Zenodo 1423160, CC BY 4.0). The simulation deglaciates the foreland lobes at 22-24 ka,
# earlier than the dated 19-18 ka; this changes neither the order against Norway nor the
# TraCE window, which starts at 16 ka.
#
# HOW THE AGE IS INTERPOLATED. Each isochrone is turned into the ice polygon of its time
# (closed rings directly; open arcs, which end offshore, are closed through the centre of
# the 15 ka ice sheet). A cell's deglaciation lies between the youngest isochrone whose
# polygon still covers it (a_in) and the next younger one (a_out); the age is interpolated
# by distance to the two lines, a_in - (a_in - a_out) * d_in / (d_in + d_out). Taking the
# youngest covering polygon credits a Younger Dryas readvance correctly. Cells inside the
# 9.7 ka remnant (Swedish Lappland, no training rows) get 9.7 ka.
#
# COMBINING. Alpine cells take the simulation's age; cells covered by neither ice sheet
# (e.g. France, Czechia, Austria north of the Danube) get DEGLAC_CAP_KA, the oldest
# Stroeven isochrone, and older Alpine ages are truncated to it: the forest uses ranks
# only, and every such cell is older than any Norwegian one. Cells still ice-covered at
# present in the simulation have no deglaciation history and get NA.

## Setup ####

dir.create("output/pl0", showWarnings = FALSE, recursive = TRUE)

# WGS84 extent for cropping CHELSA data
# Matches extent used in pl0_collatePredictors.R
eu_extent_wgs84 <- ext(c(xmin = -10, xmax = 35, ymin = 35, ymax = 72))

# TraCE stores temperatures in Kelvin; the paleo_bio01_* predictors are written in degC.
KELVIN_OFFSET <- 273.15

STROEVEN_FILE <- "data/Stroeven2016/shp/Fenno_degl_isochr_Stroeven_et_al.shp"
SEGUINOT_FILE <- "data/Seguinot2018/alpcyc.1km.epic.pp.agg.nc"
# Age for cells outside the ice sheet's 22 ka extent ("22 ka or older")
DEGLAC_CAP_KA <- 22
# Resolution of the projected grid the age is interpolated on (m), before resampling to
# the ~1 km TraCE grid
DEGLAC_RES_M <- 1000

# Tag of the rules behind the cached deglaciation layers. The cache below is reused only
# if its tag matches, so a change of rule cannot silently fall back to stale layers.
ICEFREE_RULE <- sprintf(
  "v4: Stroeven 2016 isochrones (distance-interpolated at %d m) + Seguinot 2018 Alps (%s), cap %g ka",
  DEGLAC_RES_M,
  basename(SEGUINOT_FILE),
  DEGLAC_CAP_KA
)

record_settings(
  "R/pl0_prepareCHELSATrace.R",
  deglaciation_source = "Stroeven et al. 2016 isochrones; Seguinot et al. 2018 (Alps)",
  deglaciation_alps_file = basename(SEGUINOT_FILE),
  deglaciation_cap_ka = DEGLAC_CAP_KA,
  deglaciation_res_m = DEGLAC_RES_M,
  paleo_temperature_unit = "degC"
)

## Data loading ####

cat("Loading CHELSA-TraCE21k data...\n")

### List paleoclimate files ####

paleo_dir <- "data/CHELSA/paleo"

# Get all downloaded files
bio01_files <- list.files(
  paleo_dir,
  pattern = "CHELSA_TraCE21k_bio01_.*\\.tif$",
  full.names = TRUE
)
bio12_files <- list.files(
  paleo_dir,
  pattern = "CHELSA_TraCE21k_bio12_.*\\.tif$",
  full.names = TRUE
)

cat("  Found", length(bio01_files), "bio01 files\n")
cat("  Found", length(bio12_files), "bio12 files\n")

### Parse time values from filenames ####

# Extract time values from filenames
# Format: CHELSA_TraCE21k_{var}_{time}_V.1.0.tif
# Time: -140 (16ka), 0000 (2ka), 0020 (0ka)
parse_trace_time <- function(filepath) {
  basename(filepath) |>
    str_extract("(?<=_)[-0-9]+(?=_V\\.1\\.0\\.tif$)") |>
    as.integer()
}

# Create data frame with file paths and time values
bio01_df <- tibble(
  time = parse_trace_time(bio01_files),
  file = bio01_files
) |>
  arrange(time)

bio12_df <- tibble(
  time = parse_trace_time(bio12_files),
  file = bio12_files
) |>
  arrange(time)

# Verify all variables have same time slices
if (!identical(bio01_df$time, bio12_df$time)) {
  stop("Time slices do not match across variables")
}

time_slices <- bio01_df$time
n_times <- length(time_slices)

cat(
  "  Time range:",
  min(time_slices),
  "to",
  max(time_slices),
  "(hundred-year units)\n"
)
cat("  Number of time slices:", n_times, "\n\n")

### Load raster data ####

cat("Loading and cropping rasters to European extent...\n")

# Create temporary directory for intermediate cropped files
temp_dir <- file.path("data/CHELSA/", "temp_cropped")
dir.create(temp_dir, showWarnings = FALSE, recursive = TRUE)

# Helper function to crop and write individual rasters to avoid memory issues
crop_and_stack <- function(files, var_name, time_values) {
  # Build expected temporary file paths
  temp_files <- file.path(
    temp_dir,
    paste0(var_name, "_", time_values, ".tif")
  )

  # Check if all cropped files already exist
  all_exist <- all(file.exists(temp_files))

  if (all_exist) {
    cat("    Reusing existing cropped files from", temp_dir, "\n")
  } else {
    cat("    Cropping rasters and writing to", temp_dir, "\n")

    for (i in seq_along(files)) {
      # Crop individual raster and write to temp file
      r <- rast(files[i])
      r_crop <- crop(r, eu_extent_wgs84, filename = "", overwrite = TRUE)

      # Write to temporary file
      writeRaster(
        r_crop,
        temp_files[i],
        overwrite = TRUE,
        gdal = c("COMPRESS=LZW")
      )

      # Clean up
      rm(r, r_crop)
      gc(verbose = FALSE)
    }
  }

  # Load all cropped files as a stack (now much smaller)
  stack <- rast(temp_files)
  names(stack) <- paste0(var_name, "_", time_values)

  return(stack)
}

cat("  Processing bio01 (temperature)...\n")
bio01_stack <- crop_and_stack(bio01_df$file, "bio01", time_slices) - KELVIN_OFFSET
names(bio01_stack) <- paste0("bio01_", time_slices)

cat("  Processing bio12 (precipitation)...\n")
bio12_stack <- crop_and_stack(bio12_df$file, "bio12", time_slices)

cat("  Loaded", n_times, "time slices\n")
cat(
  "  Resolution:",
  paste(res(bio01_stack)[1:2], collapse = " x "),
  "degrees\n"
)
cat(
  "  Dimensions:",
  paste(dim(bio01_stack)[1:2], collapse = " x "),
  "cells\n\n"
)

## Deglaciation age from Stroeven et al. 2016 ####

output_dir <- "data/CHELSA/paleo_derived"

years_icefreeland_file <- file.path(
  output_dir,
  "paleo_years_icefreeland_EUextent_EPSG4326.tif"
)
n_consecutive_icefree_file <- file.path(
  output_dir,
  "paleo_icefree_n_consecutive_EUextent_EPSG4326.tif"
)
icefree_rule_file <- file.path(output_dir, "paleo_icefree_rule.txt")

# Ice polygon of each isochrone, oldest first. Closed rings become polygons as they are;
# an open arc is closed through `centre`, so its polygon is the sector between the arc
# and the ice-sheet centre.
isochrone_polygons <- function(lines, centre) {
  ages <- sort(unique(lines$year2), decreasing = TRUE)
  cc <- st_coordinates(centre)[1, 1:2]
  polys <- lapply(ages, function(a) {
    parts <- lines |>
      filter(year2 == a) |>
      st_geometry() |>
      st_union() |>
      st_line_merge() |>
      st_cast("LINESTRING")
    rings <- lapply(seq_along(parts), function(i) {
      m <- st_coordinates(parts[i])[, 1:2]
      closed <- sqrt(sum((m[1, ] - m[nrow(m), ])^2)) < 1
      st_polygon(list(if (closed) m else rbind(cc, m, cc)))
    })
    st_sfc(rings, crs = st_crs(lines)) |> st_make_valid() |> st_union()
  })
  st_sf(age = ages, geometry = do.call(c, polys))
}

# Deglaciation age (years) and the 29-14 ka glaciated footprint of the Seguinot et al.
# 2018 simulation. The file's x/y variables carry no CF attributes, so GDAL leaves it
# without georeference; the extent is set from x/y here, and rows, stored south to
# north, are flipped.
read_seguinot <- function(file) {
  h <- hdf5r::H5File$new(file, "r")
  x <- h[["x"]][]
  y <- h[["y"]][]
  h$close_all()
  s <- sds(file)
  r <- c(s["deglacage"], s["mis2print"])
  half <- (x[2] - x[1]) / 2
  ext(r) <- ext(min(x) - half, max(x) + half, min(y) - half, max(y) + half)
  crs(r) <- "EPSG:32632" # proj4 in the global attributes: UTM zone 32, WGS84
  if (y[2] > y[1]) {
    r <- flip(r, "vertical")
  }
  names(r) <- c("deglacage", "mis2print")
  r
}

# Deglaciation age (ka) on a projected template raster; see the header for the rule
deglaciation_age <- function(lines, polys, template, cap) {
  ages <- polys$age
  n <- length(ages)
  inside <- rast(lapply(seq_len(n), function(i) {
    rasterize(vect(polys[i, ]), template, background = 0)
  })) |>
    values()
  dist <- rast(lapply(ages, function(a) {
    rasterize(vect(filter(lines, year2 == a)), template, touches = TRUE) |>
      distance()
  })) |>
    values()

  # Index of the youngest covering polygon (columns run oldest to youngest); 0 = none
  k_in <- do.call(pmax, as.data.frame(inside * rep(seq_len(n), each = nrow(inside))))
  age <- rep(cap, nrow(inside))
  age[which(k_in == n)] <- ages[n]
  mid <- which(k_in > 0 & k_in < n)
  a_in <- ages[k_in[mid]]
  a_out <- ages[k_in[mid] + 1]
  d_in <- dist[cbind(mid, k_in[mid])]
  d_out <- dist[cbind(mid, k_in[mid] + 1)]
  # Where two isochrones run on top of each other (11.6, 12.7 and 13 ka along parts of
  # the Norwegian coast) both distances are 0: take the midpoint
  w_in <- ifelse(d_in + d_out > 0, d_in / (d_in + d_out), 0.5)
  age[mid] <- a_in - (a_in - a_out) * w_in

  out <- template
  values(out) <- age
  out
}

if (
  file.exists(years_icefreeland_file) &&
    file.exists(n_consecutive_icefree_file) &&
    file.exists(icefree_rule_file) &&
    identical(readLines(icefree_rule_file, warn = FALSE), ICEFREE_RULE)
) {
  cat("Loading existing deglaciation layers from", output_dir, "\n")
  years_icefreeland <- rast(years_icefreeland_file)
  n_consecutive_icefree <- rast(n_consecutive_icefree_file)
} else {
  cat("Interpolating deglaciation age from the Stroeven et al. 2016 isochrones...\n")

  isochrones <- st_read(STROEVEN_FILE, quiet = TRUE)
  centre <- isochrones |>
    filter(year2 == 15) |>
    st_geometry() |>
    st_union() |>
    st_line_merge() |>
    st_cast("POLYGON") |>
    st_centroid()
  ice_polygons <- isochrone_polygons(isochrones, centre)

  # Interpolate on a projected grid (the isochrones' UTM 34N) around the ice sheet, then
  # resample to the TraCE grid; everything beyond that grid is outside the ice sheet
  deglac_template <- rast(
    ext(st_bbox(isochrones)) + 50000,
    resolution = DEGLAC_RES_M,
    crs = st_crs(isochrones)$wkt
  )
  age_ka <- deglaciation_age(isochrones, ice_polygons, deglac_template, DEGLAC_CAP_KA) |>
    project(bio01_stack[[1]], method = "bilinear")
  age_ka <- ifel(is.na(age_ka), DEGLAC_CAP_KA, age_ka)

  # Alps: the simulation's age inside its 29-14 ka footprint; 0 = still ice-covered at
  # present in the simulation -> NA. Nearest neighbour, as both grids are ~1 km.
  alps <- read_seguinot(SEGUINOT_FILE)
  alps_ka <- ifel(alps$mis2print == 1, alps$deglacage / 1000, NA) |>
    project(bio01_stack[[1]], method = "near")
  age_ka <- ifel(is.na(alps_ka), age_ka, ifel(alps_ka == 0, NA, alps_ka))
  age_ka <- ifel(age_ka > DEGLAC_CAP_KA, DEGLAC_CAP_KA, age_ka)

  plot(age_ka, main = "Deglaciation age (ka): Stroeven et al. 2016 + Seguinot et al. 2018")

  years_icefreeland <- age_ka * 1000
  names(years_icefreeland) <- "paleo_years_icefreeland"

  # Number of TraCE slices no older than the deglaciation: the most recent slices the
  # ice-free climate statistics run over. Collinear with years_icefreeland; written for
  # the record and for calc_paleo() below, and excluded from the predictor stacks.
  years_bp <- (max(time_slices) - time_slices) * 100
  n_consecutive_icefree <- sum(rast(lapply(years_bp, function(b) years_icefreeland >= b)))
  names(n_consecutive_icefree) <- "paleo_icefree_n_consecutive"

  writeRaster(
    years_icefreeland,
    years_icefreeland_file,
    overwrite = TRUE,
    names = "paleo_years_icefreeland"
  )
  writeRaster(
    n_consecutive_icefree,
    n_consecutive_icefree_file,
    overwrite = TRUE,
    names = "paleo_icefree_n_consecutive"
  )
  writeLines(ICEFREE_RULE, icefree_rule_file)
}

minmax(years_icefreeland)
plot(years_icefreeland)

## Prepare climate data ####

# Ice-free period (bio01, bio12):
#   - Mean: average conditions during ice-free land period
#   - Sum: cumulative energy/water during ice-free land period
# Entire 16ka period (bio01, bio12):
#   - Mean: average conditions across all time slices
#   - Sum: cumulative energy/water across all time slices
# Total: 8 derived paleoclimate variables (2 vars × 2 periods x 2 stats)

# One builder for all eight statistics, so mean and sum, ice-free and whole-period, are
# the same code with two switches. `stat` is mean or sum. With `consecutive = TRUE` the
# LAST column of the matrix terra::app() passes is the per-cell count of consecutive
# slices no older than the deglaciation (NA -> NA; at least 1, since every cell is
# ice-free at present) and the statistic runs over only the most recent
# that many slices; with `consecutive = FALSE` it runs over every slice, NA only where
# all slices are NA. Works whether app() hands over a matrix (cells as rows) or a vector.
calc_paleo <- function(stat, consecutive) {
  function(x) {
    if (!is.matrix(x)) {
      x <- matrix(x, nrow = 1)
    }
    if (!consecutive) {
      return(apply(x, 1, function(v) {
        if (all(is.na(v))) NA_real_ else stat(v, na.rm = TRUE)
      }))
    }
    n_consecutive <- x[, ncol(x)]
    climate <- x[, -ncol(x), drop = FALSE]
    n_times <- ncol(climate)
    vapply(seq_len(nrow(x)), function(i) {
      n <- n_consecutive[i]
      if (is.na(n)) {
        return(NA_real_)
      }
      if (n == 0) {
        return(NA_real_)
      }
      stat(climate[i, (n_times - n + 1):n_times], na.rm = TRUE)
    }, numeric(1))
  }
}

calc_mean_consecutive_rows <- calc_paleo(mean, consecutive = TRUE)
calc_sum_consecutive_rows <- calc_paleo(sum, consecutive = TRUE)
calc_mean_all <- calc_paleo(mean, consecutive = FALSE)
calc_sum_all <- calc_paleo(sum, consecutive = FALSE)

## During consecutive ice-free land period ####

cat("Calculating climate during consecutive ice-free periods...\n")

# Mean bio01

# Combine bio01 stack and consecutive count
bio01_consecutive_stack <- c(bio01_stack, n_consecutive_icefree)
mean_bio01_icefree <- app(bio01_consecutive_stack, calc_mean_consecutive_rows)
names(mean_bio01_icefree) <- "paleo_bio01_mean_icefree"

cat("  Mean bio01 during consecutive ice-free period calculated\n")

# Mean bio12

# Same for bio12
bio12_consecutive_stack <- c(bio12_stack, n_consecutive_icefree)
mean_bio12_icefree <- app(bio12_consecutive_stack, calc_mean_consecutive_rows)
names(mean_bio12_icefree) <- "paleo_bio12_mean_icefree"

cat("  Mean bio12 during consecutive ice-free period calculated\n")

# Sum bio01

# Sum of bio01 values during consecutive ice-free period
sum_bio01_icefree <- app(bio01_consecutive_stack, calc_sum_consecutive_rows)
names(sum_bio01_icefree) <- "paleo_bio01_sum_icefree"

cat("  Sum bio01 during consecutive ice-free period calculated\n")

# Sum bio12

# Sum of bio12 values during consecutive ice-free period
sum_bio12_icefree <- app(bio12_consecutive_stack, calc_sum_consecutive_rows)
names(sum_bio12_icefree) <- "paleo_bio12_sum_icefree"

cat("  Sum bio12 during consecutive ice-free period calculated\n\n")

## During entire 16ka period ####

cat("Calculating climate over entire 16ka period...\n")

# Mean of bio01 across all time slices
mean_bio01_16ka <- app(bio01_stack, calc_mean_all)
names(mean_bio01_16ka) <- "paleo_bio01_mean_16ka"

cat("  Mean bio01 over 16ka period calculated\n")

# Mean of bio12 across all time slices
mean_bio12_16ka <- app(bio12_stack, calc_mean_all)
names(mean_bio12_16ka) <- "paleo_bio12_mean_16ka"

cat("  Mean bio12 over 16ka period calculated\n")

# Sum of bio01 across all time slices
sum_bio01_16ka <- app(bio01_stack, calc_sum_all)
names(sum_bio01_16ka) <- "paleo_bio01_sum_16ka"

cat("  Sum bio01 over 16ka period calculated\n")

# Sum of bio12 across all time slices
sum_bio12_16ka <- app(bio12_stack, calc_sum_all)
names(sum_bio12_16ka) <- "paleo_bio12_sum_16ka"

cat("  Sum bio12 over 16ka period calculated\n\n")

## Write outputs ####

cat("Writing output files...\n")

output_dir <- "data/CHELSA/paleo_derived"

# Mean bio01 during ice-free period
writeRaster(
  mean_bio01_icefree,
  file.path(output_dir, "paleo_bio01_mean_icefree_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio01_mean_icefree"
)

# Mean bio12 during ice-free period
writeRaster(
  mean_bio12_icefree,
  file.path(output_dir, "paleo_bio12_mean_icefree_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio12_mean_icefree"
)

# Sum bio01 during ice-free period
writeRaster(
  sum_bio01_icefree,
  file.path(output_dir, "paleo_bio01_sum_icefree_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio01_sum_icefree"
)

# Sum bio12 during ice-free period
writeRaster(
  sum_bio12_icefree,
  file.path(output_dir, "paleo_bio12_sum_icefree_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio12_sum_icefree"
)

# Mean bio01 over entire 16ka period
writeRaster(
  mean_bio01_16ka,
  file.path(output_dir, "paleo_bio01_mean_16ka_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio01_mean_16ka"
)

# Mean bio12 over entire 16ka period
writeRaster(
  mean_bio12_16ka,
  file.path(output_dir, "paleo_bio12_mean_16ka_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio12_mean_16ka"
)

# Sum bio01 over entire 16ka period
writeRaster(
  sum_bio01_16ka,
  file.path(output_dir, "paleo_bio01_sum_16ka_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio01_sum_16ka"
)

# Sum bio12 over entire 16ka period
writeRaster(
  sum_bio12_16ka,
  file.path(output_dir, "paleo_bio12_sum_16ka_EUextent_EPSG4326.tif"),
  overwrite = TRUE,
  names = "paleo_bio12_sum_16ka"
)

# Clean up temporary directory
cat("\nCleaning up temporary files...\n")
unlink(temp_dir, recursive = TRUE)

cat("\nProcessing complete!\n")
cat("Output directory:", output_dir, "\n\n")

# sessionInfo ####

sessioninfo::session_info()
