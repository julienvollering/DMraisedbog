# Derive paleoclimate predictors from CHELSA-TraCE21k ####

# PURPOSE: Turns the 21k-year TraCE series into the paleo_* predictors, chiefly time since deglaciation and long-run temperature/precipitation summaries.

library(tidyverse)
library(terra)

# Prepare CHELSA-TraCE21k Paleoclimate Data
#
# Objective: Process CHELSA-TraCE21k paleoclimate data to derive predictors
# - Consecutive years as ice-free land (calculated from present -- ice-free and above sea level)
# - Mean bio01 and bio12 during ice-free land period
# - Sum bio01 and bio12 during ice-free land period
# - Mean bio01 and bio12 during entire 16ka period
# - Sum bio01 and bio12 during entire 16ka period
#
# Ice-free definition: (glz NA OR glz <= present-day orog) AND orog of the slice > 0
# Output: Native CHELSA resolution (~1km), cropped to European extent
#
# WHY glz IS COMPARED WITH THE TERRAIN. glz is the "surface elevation of the glaciers
# above sea level" (CHELSA-TraCE21k technical specification), not an ice thickness.
# Karger et al. (2023, Clim. Past 19:439, p. 448) call a cell glaciated where the
# simulated glacier height lies above the paleo-terrain, i.e. today's terrain corrected
# for sea level. Present-day orog stands in for that terrain; the sea-level term is left
# out (it moves only the coastal margin by tens of metres). The orog of the slice itself
# cannot serve: it already includes the ice surface, so glz never exceeds it. The former
# rule (glz <= 10 m) read glz as a thickness and coded 45% of Norwegian land, mostly
# the uplands, as glaciated today (spec diff P1, review/specdiff_report.md).

## Setup ####

dir.create("output/pl0", showWarnings = FALSE, recursive = TRUE)

# WGS84 extent for cropping CHELSA data
# Matches extent used in pl0_collatePredictors.R
eu_extent_wgs84 <- ext(c(xmin = -10, xmax = 35, ymin = 35, ymax = 72))

# Above sea level: surface altitude > 0m
sea_threshold <- 0
# TraCE stores temperatures in Kelvin; the paleo_bio01_* predictors are written in degC.
KELVIN_OFFSET <- 273.15

# Tag of the rules behind the cached ice-free layers. The cache below is reused only if
# its tag matches, so a change of rule cannot silently fall back to stale layers.
ICEFREE_RULE <- "v2: (glz NA | glz <= orog_present) & orog_t > 0; age = first ice-free slice"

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
glz_files <- list.files(
  paleo_dir,
  pattern = "CHELSA_TraCE21k_glz_.*\\.tif$",
  full.names = TRUE
)
orog_files <- list.files(
  paleo_dir,
  pattern = "CHELSA_TraCE21k_orog_.*\\.tif$",
  full.names = TRUE
)

cat("  Found", length(bio01_files), "bio01 files\n")
cat("  Found", length(bio12_files), "bio12 files\n")
cat("  Found", length(glz_files), "glz files\n")
cat("  Found", length(orog_files), "orog files\n")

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

glz_df <- tibble(
  time = parse_trace_time(glz_files),
  file = glz_files
) |>
  arrange(time)

orog_df <- tibble(
  time = parse_trace_time(orog_files),
  file = orog_files
) |>
  arrange(time)

# Verify all variables have same time slices
if (
  !identical(bio01_df$time, bio12_df$time) ||
    !identical(bio01_df$time, glz_df$time) ||
    !identical(bio01_df$time, orog_df$time)
) {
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

cat("  Processing glz (ice sheet altitude)...\n")
glz_stack <- crop_and_stack(glz_df$file, "glz", time_slices)

cat("  Processing orog (surface altitude)...\n")
orog_stack <- crop_and_stack(orog_df$file, "orog", time_slices)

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

## Calculate ice-free land masks ####

output_dir <- "data/CHELSA/paleo_derived"

# Define output file paths
years_icefreeland_file <- file.path(
  output_dir,
  "paleo_years_icefreeland_EUextent_EPSG4326.tif"
)
n_consecutive_icefree_file <- file.path(
  output_dir,
  "paleo_icefree_n_consecutive_EUextent_EPSG4326.tif"
)
icefree_rule_file <- file.path(output_dir, "paleo_icefree_rule.txt")

# Reuse the cached layers only if they exist and were built by the current rule
if (
  file.exists(years_icefreeland_file) &&
    file.exists(n_consecutive_icefree_file) &&
    file.exists(icefree_rule_file) &&
    identical(readLines(icefree_rule_file, warn = FALSE), ICEFREE_RULE)
) {
  cat("Loading existing ice-free land calculations from", output_dir, "\n")

  years_icefreeland <- rast(years_icefreeland_file)
  n_consecutive_icefree <- rast(n_consecutive_icefree_file)

  cat("  Loaded years_icefreeland and n_consecutive_icefree\n")
  minmax(years_icefreeland)
  minmax(n_consecutive_icefree)
  plot(years_icefreeland)
  plot(n_consecutive_icefree)
} else {
  cat("Calculating ice-free land masks...\n")

  # For each time slice: ice-free land = no glacier surface above today's terrain, and
  # the slice's surface above its sea level (see the header for why)
  stopifnot(max(time_slices) == 20)
  orog_present <- orog_stack[[which.max(time_slices)]]
  ice_free_land_stack <- (is.na(glz_stack) | (glz_stack <= orog_present)) &
    (orog_stack > sea_threshold)
  names(ice_free_land_stack) <- paste0("icefreeland_", time_slices)

  plot(ice_free_land_stack)

  ## Calculate years since deglaciation ####

  cat("Calculating years since deglaciation...\n")

  # Convert time slices to actual years (hundred-year units to years)
  # Present is time = 20
  years_bp <- (max(time_slices) - time_slices) * 100

  # Years since deglaciation for each cell: the age of the oldest slice in the unbroken
  # ice-free run that ends at present. That is the earliest slice at which the cell is
  # known to be ice-free, so no cell is credited with time before its ground was free of
  # ice; the true date lies up to one slice interval earlier (spec diff P4). A cell
  # ice-free in every slice gets the age of the oldest slice (16 ka), i.e. ">= 16 ka".
  # A cell that is not ice-free land today (glacier, or at or below sea level in TraCE)
  # has no deglaciation history and gets NA, not 0: a 0 would stand for "deglaciated
  # this year" and, carried into the climate means, for 0 K.
  calc_years_since_deglac <- function(ice_free_values) {
    # ice_free_values: vector of TRUE/FALSE from oldest to most recent
    # Return: c(years since deglaciation, number of consecutive ice-free slices)

    n <- length(ice_free_values)

    if (is.na(ice_free_values[n]) || !ice_free_values[n]) {
      return(c(NA_real_, NA_real_))
    }

    # Walk back from present; an NA slice breaks the run like an ice-covered one
    first_free <- n
    for (i in n:1) {
      if (is.na(ice_free_values[i]) || !ice_free_values[i]) {
        break
      }
      first_free <- i
    }

    return(c(years_bp[first_free], n - first_free + 1))
  }

  # Apply function across all cells (returns 2 layers: years and count)
  deglac_results <- app(ice_free_land_stack, calc_years_since_deglac)

  # Split into separate rasters
  years_icefreeland <- deglac_results[[1]]
  names(years_icefreeland) <- "paleo_years_icefreeland"

  n_consecutive_icefree <- deglac_results[[2]]
  names(n_consecutive_icefree) <- "paleo_icefree_n_consecutive"

  cat("  Years since deglaciation calculated\n")
  cat("  Number of consecutive ice-free slices calculated\n")
  minmax(years_icefreeland)
  minmax(n_consecutive_icefree)
  plot(years_icefreeland)
  plot(n_consecutive_icefree)

  # Years since deglaciation
  writeRaster(
    years_icefreeland,
    years_icefreeland_file,
    overwrite = TRUE,
    names = "paleo_years_icefreeland"
  )

  # Number of consecutive ice-free time slices. Written for the record only: with evenly
  # spaced slices it is collinear with years_icefreeland, and pl0_collatePredictors.R
  # excludes it from the predictor stacks.
  writeRaster(
    n_consecutive_icefree,
    n_consecutive_icefree_file,
    overwrite = TRUE,
    names = "paleo_icefree_n_consecutive"
  )

  writeLines(ICEFREE_RULE, icefree_rule_file)
}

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
# ice-free slices (NA -> NA; 0 cannot occur since v2 of the ice-free rule) and the statistic runs over only the most recent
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
