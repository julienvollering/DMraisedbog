# The climate history of today's bogs against their future climate ####

# PURPOSE: Asks whether the projected 2071-2100 climate of today's Norwegian raised bogs lies inside the climate those same bogs have lived through since an assumed fen-to-bog transition age t0, using two palaeoclimate records.

# REPORTED IN: Methods "The climate history of today's raised bogs"; Results "The future
# against the bogs' own past" (fig-climatehistory); S2 Text; S7 Table. Drawn and tabulated by
# ms/make_figures.R ("climate history" section) from the climatehistory_*.csv written here.
# Not reported: the TraCE baseline check, the low-elevation flag and the reference hull,
# each tagged NOT REPORTED below. History: plan_climateHistory.md.
#
# WHY. pl2_exploreOccupancy.R compares the future with the climates bogs occupy TODAY, across
# space. Raised bogs are millennial structures, so this script compares it with the climate
# the bogs have persisted through. Model-free and read-only to the model.
#
# THE ONE UNKNOWN IS t0, the age at which a bog became a bog, so every share is computed over
# a sweep of t0.
#
# UNIT. The ~1 km TraCE/CHELSA pixel holding each Norwegian bog cell (several 250 m cells
# share a pixel). Pixels are NOT independent: all of Norway sits in a handful of climate-model
# cells, so the shares are descriptive and carry no sampling error.
#
# THREE DEFINITIONS of "inside the past":
#   2  pooled convex hull of every bog pixel's experienced (bio10, bio12). THE MAIN MEASURE.
#   1  own past, a sensitivity: future bio10 no warmer than the warmest slice in that pixel's
#      own window. Its exceedance in degrees C is written per pixel.
#   3  pooled density, a sensitivity: inside the 95% highest-density region. Trims the rare
#      warm slices by design, and is not monotone in t0.

library(tidyverse)
library(terra)

source("R/config.R")
source("R/functions.R")

## Configuration ####

SERIES_DIR <- "data/CHELSA/paleo_derived"

# t0 sweep, ka b2k. TraCE time t (hundred-year units) is age (20 - t) * 100 years b2k; the
# literature quotes BP (= b1950), 50 years younger. Stated once here, ignored below.
T0_GRID <- seq(0, 10, by = 0.5)

# Pooled density region (definition 3): the highest-density region holding this share of
# the experienced climate mass.
HDR_LEVEL <- 0.95

# CCSM3 T31 grid: 3.75 degrees in longitude, Gaussian latitudes ~3.71 degrees apart. The grid
# below approximates it; that is enough to count the climate-model cells the pixels share
# (S2 Text, Limits).
GCM_DLON <- 3.75
GCM_DLAT <- 3.71

# NOT REPORTED: pixels whose mean bog-cell elevation is below this may have emerged from the
# sea later than the TraCE palaeotopography says, so the deglaciation cap is a MAXIMUM age
# there. Flagged, never dropped. A rough stand-in for the Norwegian marine limit.
LOW_ELEVATION_FLAG_M <- 150

# Assumed ages (ka) at which the headline is printed. Every output holds all of T0_GRID.
HEADLINE_AGES <- c(0, 2, 4, 6, 8, 10)

record_settings(
  "R/pl2_exploreClimateHistory.R",
  t0_grid = range(T0_GRID),
  t0_step = diff(T0_GRID)[1],
  hdr_level = HDR_LEVEL,
  gcm_cell_deg = c(GCM_DLON, GCM_DLAT),
  low_elevation_flag_m = LOW_ELEVATION_FLAG_M,
  scenarios = FUTURE_SCENARIOS,
  axes_primary = c("bio10", "bio12")
)

## Bog pixels ####

# The same cells as future_bog in pl2_exploreOccupancy.R: Norwegian bog presences in the
# current training frame. Never a resample.
mf <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE)
bog_cells <- mf |>
  filter(scenario == "current", response == "bog", dataset == "NO") |>
  select(x, y, elevation)

series <- c("bio10", "bio12", "bio18", "bio06") |>
  set_names() |>
  map(\(v) rast(file.path(SERIES_DIR, paste0("trace_series_", v, "_Norway.tif"))))
times <- as.integer(sub("^t", "", names(series$bio10)))
ages_ka <- (20 - times) / 10 # ka b2k

pts <- vect(bog_cells, geom = c("x", "y"), crs = "EPSG:3035") |> project("EPSG:4326")
bog_cells$pixel <- cellFromXY(series$bio10, crds(pts))

pixels <- bog_cells |>
  group_by(pixel) |>
  summarise(n_cells = n(), elevation = mean(elevation), .groups = "drop")
pixels <- bind_cols(pixels, as_tibble(xyFromCell(series$bio10, pixels$pixel))) |>
  rename(lon = x, lat = y)
pix_xy <- as.matrix(pixels[c("lon", "lat")])

cat("Norwegian bog cells:", nrow(bog_cells), "-> distinct TraCE pixels:", nrow(pixels), "\n")

## Climate at the pixels ####

# TraCE series: pixels x slices, oldest first (layer order is time ascending).
trace_mat <- map(series, \(s) as.matrix(terra::extract(s, pixels$pixel)))

# CHELSA v2.1 at the same pixel centres. Same 30 arcsec grid as TraCE, so a centre read is
# that pixel's value.
axis_vars <- names(series)
chelsa_at <- function(scenario, ssp = FUTURE_SCENARIO) {
  chelsa_native_stack(scenario, ssp)[[axis_vars]] |>
    terra::extract(pix_xy, method = "simple") |>
    as_tibble()
}
current <- chelsa_at("current")
future <- FUTURE_SCENARIOS |>
  set_names() |>
  map(\(ssp) chelsa_at("future", ssp))

# Deglaciation cap: a bog cannot be older than its ground.
icefree_ka <- rast(file.path(SERIES_DIR, "paleo_years_icefreeland_EUextent_EPSG4326.tif")) |>
  terra::extract(pix_xy, method = "simple") |>
  pull(1) / 1000

ok <- complete.cases(do.call(cbind, trace_mat), current, do.call(cbind, future), icefree_ka)
cat("Pixels dropped for missing climate (coast/edge):", sum(!ok), "of", length(ok), "\n")

pixels <- pixels[ok, ] |>
  mutate(
    icefree_ka = icefree_ka[ok],
    low_elevation = elevation < LOW_ELEVATION_FLAG_M,
    gcm_cell = paste(
      floor((lon + GCM_DLON / 2) / GCM_DLON), floor(lat / GCM_DLAT),
      sep = "_"
    )
  )
trace_mat <- map(trace_mat, \(m) m[ok, , drop = FALSE])
current <- current[ok, ]
future <- map(future, \(f) f[ok, ])
n_pix <- nrow(pixels)

cat("Pixels analysed:", n_pix, "in", n_distinct(pixels$gcm_cell), "approximate GCM cells\n")
print(count(pixels, gcm_cell, name = "n_pixels"))
cat("Pixels flagged low-elevation (<", LOW_ELEVATION_FLAG_M, "m):", sum(pixels$low_elevation), "\n")
cat("Deglaciation age at the pixels (ka), quantiles:\n")
print(round(quantile(pixels$icefree_ka, c(0, 0.05, 0.5, 0.95, 1)), 1))

## TraCE baseline against CHELSA 1981-2010 ####

# NOT REPORTED: a diagnostic, printed only. The last TraCE slice (t = 20) is the 1900-1990
# mean; CHELSA v2.1 current is 1981-2010. CHELSA-TraCE is itself delta-downscaled onto a
# CHELSA climatology, so this checks the plumbing of the baseline, not HTM fidelity.
last <- length(times)
offset <- map_dfr(axis_vars, \(v) {
  d <- trace_mat[[v]][, last] - current[[v]]
  r <- trace_mat[[v]][, last] / current[[v]]
  tibble(
    variable = v,
    median_trace_minus_chelsa = median(d),
    q05 = quantile(d, 0.05), q95 = quantile(d, 0.95),
    median_ratio_trace_over_chelsa = median(r)
  )
})
cat("\nTraCE last slice (t = 20) minus CHELSA 1981-2010 at the bog pixels:\n")
print(offset |> mutate(across(where(is.numeric), \(x) round(x, 3))))

# The simulated HTM anomaly, for comparison with proxy summer-temperature reconstructions
# (S2 Text): per pixel, warmest 8-6 ka slice and mean of 8-6 ka, minus the last slice.
htm <- ages_ka >= 6 & ages_ka <= 8
htm_anomaly <- tibble(
  variable = "bio10",
  median_htm_max_minus_t20 =
    median(apply(trace_mat$bio10[, htm], 1, max) - trace_mat$bio10[, last]),
  median_htm_mean_minus_t20 =
    median(rowMeans(trace_mat$bio10[, htm]) - trace_mat$bio10[, last])
)

## Experienced climate: two records, on the CHELSA 1981-2010 baseline ####

# Two independent records of the bogs' past, run in parallel and never blended:
#   delta   TraCE21k, centennial: CHELSA 1981-2010 + (slice - last slice) - D_trace
#   epoch2  EPOCH-2 pollen reconstruction, millennial: CHELSA 1981-2010 + anomaly - D_epoch2
#   raw     TraCE21k as it is (sensitivity)
# D is the observed JJA warming from each record's own present (TraCE: 1900-1990; EPOCH-2:
# ~1850, taken as 1850-1900) to 1981-2010, from Berkeley Earth (pl0_prepareBaselineOffsets.R).
# Without it the past is too warm by D. D is a summer quantity, so it is applied to bio10
# only; bio06 (winter) keeps the plain delta and is read as a sensitivity.
# Precipitation: TraCE as a RATIO (an additive delta can go negative at dry sites); EPOCH-2
# is additive in mm/day by construction, converted to mm/yr and floored. No precipitation
# offset is applied (Methods).
# Each version carries its own age vector (ka): TraCE's 101 centennial slices, EPOCH-2's 13
# slices (cal BP; the 50-yr b2k/b1950 difference is immaterial at 1000-yr spacing). EPOCH-2 is
# not interpolated between slices.
offsets <- rast("data/BerkeleyEarth/baseline_offsets_jja_Norway.tif") |>
  terra::extract(pix_xy, method = "bilinear") |>
  as_tibble()
epoch2 <- c("tanom_jja", "panom_ann", "tanom_jja_se") |>
  set_names() |>
  map(\(v) {
    rast(file.path("data/EPOCH2", paste0("epoch2_", v, "_Norway.tif"))) |>
      terra::extract(pix_xy, method = "bilinear") |>
      as.matrix()
  })
epoch2_ages_ka <- as.numeric(sub("^a", "", colnames(epoch2$tanom_jja))) / 1000
stopifnot(!anyNA(offsets), !anyNA(epoch2$tanom_jja), !anyNA(epoch2$panom_ann))
cat("\nBaseline offsets at the bog pixels (C), median [range]:\n")
print(summarise(offsets, across(everything(), \(x) sprintf("%.2f [%.2f, %.2f]", median(x), min(x), max(x)))))
write_csv(
  bind_cols(tibble(pixel = pixels$pixel), offsets),
  "output/pl2/climatehistory_baseline_offsets.csv",
  append = FALSE
)

# EPOCH-2's HTM next to TraCE's (anomalies against each record's own present, before D).
epoch2_htm <- epoch2$tanom_jja[, epoch2_ages_ka >= 6 & epoch2_ages_ka <= 8, drop = FALSE]
htm_anomaly <- add_row(
  htm_anomaly,
  variable = "tanom_jja (EPOCH-2, vs ~1850)",
  median_htm_max_minus_t20 = median(apply(epoch2_htm, 1, max)),
  median_htm_mean_minus_t20 = median(rowMeans(epoch2_htm))
)
print(htm_anomaly |> mutate(across(where(is.numeric), \(x) round(x, 2))))
write_csv(htm_anomaly, "output/pl2/climatehistory_htm_anomaly.csv", append = FALSE)

is_temperature <- function(v) v %in% c("bio10", "bio06")
trace_delta <- map(set_names(axis_vars), \(v) {
  m <- trace_mat[[v]]
  if (is_temperature(v)) {
    current[[v]] + (m - m[, last]) - if (v == "bio10") offsets$D_trace else 0
  } else {
    current[[v]] * (m / m[, last])
  }
})
history <- list(
  delta = c(trace_delta, list(ages = ages_ka)),
  epoch2 = list(
    bio10 = current$bio10 - offsets$D_epoch2 + epoch2$tanom_jja,
    bio12 = pmax(current$bio12 + 365 * epoch2$panom_ann, 1),
    ages = epoch2_ages_ka
  ),
  raw = c(trace_mat, list(ages = ages_ka))
)

# The series and the future values at the pixels, for ms/make_figures.R (which draws from
# pipeline outputs only). Both records, each pixel's own ice-free window only.
series_out <- map_dfr(c("delta", "epoch2"), \(ver) {
  h <- history[[ver]]
  tibble(
    record = ver,
    pixel = rep(pixels$pixel, times = length(h$ages)),
    age_ka = rep(h$ages, each = n_pix),
    icefree_ka = rep(pixels$icefree_ka, times = length(h$ages)),
    bio10 = as.vector(h$bio10),
    bio12 = as.vector(h$bio12),
    bio10_se = if (ver == "epoch2") as.vector(epoch2$tanom_jja_se) else NA_real_
  ) |>
    filter(age_ka <= icefree_ka | age_ka == min(h$ages)) |>
    select(-icefree_ka)
})
write_csv(series_out, "output/pl2/climatehistory_series.csv", append = FALSE)

future_out <- imap_dfr(future, \(f, ssp) tibble(
  scenario = ssp, pixel = pixels$pixel, bio10 = f$bio10, bio12 = f$bio12
))
write_csv(future_out, "output/pl2/climatehistory_future.csv", append = FALSE)

## Containment ####

# Window mask for t0: slice ages <= min(t0, deglaciation age). The youngest slice (the
# record's present) is always in.
window_mask <- function(t0, ages) {
  outer(pmin(t0, pixels$icefree_ka), ages, ">=") |
    col(matrix(0, n_pix, length(ages))) == which.min(ages)
}

row_max_in <- function(m, w) apply(ifelse(w, m, -Inf), 1, max)

# Point-in-convex-polygon by edge cross products; orientation-free.
in_hull <- function(px, py, ex, ey) {
  keep <- is.finite(ex) & is.finite(ey)
  ex <- ex[keep]
  ey <- ey[keep]
  h <- chull(ex, ey)
  hx <- ex[h]
  hy <- ey[h]
  if (length(h) < 3) {
    return(rep(FALSE, length(px)))
  }
  j <- c(2:length(h), 1)
  cr <- outer(py, hy, "-") * rep(hx[j] - hx, each = length(px)) -
    outer(px, hx, "-") * rep(hy[j] - hy, each = length(px))
  tol <- 1e-9 * max(abs(cr))
  apply(cr, 1, \(r) all(r >= -tol) || all(r <= tol))
}

# Weighted 2-D Gaussian KDE on axes standardised by the current bog pixels. Each pixel
# carries weight w_i spread evenly over its window, so a pixel with a long history does not
# outweigh one with a short history. Evaluated on a grid; points read off the nearest node.
std <- c(sd(current$bio10), sd(current$bio12))
in_hdr <- function(px, py, ex, ey, ew, level = HDR_LEVEL, n_grid = 120) {
  ex <- ex / std[1]
  ey <- ey / std[2]
  px <- px / std[1]
  py <- py / std[2]
  ew <- ew / sum(ew)
  bw <- c(MASS::bandwidth.nrd(ex), MASS::bandwidth.nrd(ey)) / 4 # kde2d convention
  gx <- seq(min(ex, px) - 3 * bw[1], max(ex, px) + 3 * bw[1], length.out = n_grid)
  gy <- seq(min(ey, py) - 3 * bw[2], max(ey, py) + 3 * bw[2], length.out = n_grid)
  kx <- dnorm(outer(gx, ex, "-") / bw[1])
  ky <- dnorm(outer(gy, ey, "-") / bw[2])
  dens <- kx %*% (ew * t(ky))
  node <- function(v, g) pmin(pmax(round((v - g[1]) / (g[2] - g[1])) + 1, 1), length(g))
  d_e <- dens[cbind(node(ex, gx), node(ey, gy))]
  o <- order(d_e)
  cut <- d_e[o][which(cumsum(ew[o]) >= 1 - level)[1]]
  dens[cbind(node(px, gx), node(py, gy))] >= cut
}

# Share of the future pixels inside the past ("coverage"; the manuscript quotes 1 - coverage,
# "unprecedented"), for one t0, one record, one scenario and one axis pair.
coverage <- function(t0, hist, fut, tvar, mvar) {
  win <- window_mask(t0, hist$ages)
  fx <- fut[[tvar]]
  fy <- fut[[mvar]]
  e_x <- hist[[tvar]][win]
  e_y <- hist[[mvar]][win]
  # Each pixel's weight spread over its window slices.
  e_w <- (win / rowSums(win))[win]

  tibble(
    definition = c("1 own past", "2 pooled hull", "3 pooled density"),
    coverage = c(
      mean(fx - row_max_in(hist[[tvar]], win) <= 0),
      mean(in_hull(fx, fy, e_x, e_y)),
      mean(in_hdr(fx, fy, e_x, e_y, e_w))
    )
  )
}

# Exceedance-only coverage on a single temperature axis (bio06 sensitivity).
coverage_exceedance <- function(t0, hist, fut, tvar) {
  mean(fut[[tvar]] - row_max_in(hist[[tvar]], window_mask(t0, hist$ages)) <= 0)
}

## Coverage curves ####

AXES <- list(
  primary = c("bio10", "bio12"),
  bio18 = c("bio10", "bio18")
)

# EPOCH-2 has no bio18, and the raw record is a sensitivity on the primary axes only.
has_axes <- function(ver, ax) {
  all(AXES[[ax]] %in% names(history[[ver]])) && !(ver == "raw" && ax != "primary")
}
grid_runs <- expand_grid(
  scenario = FUTURE_SCENARIOS,
  version = names(history),
  axes = names(AXES),
  t0 = T0_GRID
) |>
  filter(map2_lgl(version, axes, has_axes))

curves <- grid_runs |>
  mutate(res = pmap(list(scenario, version, axes, t0), \(ssp, ver, ax, t0) {
    coverage(t0, history[[ver]], future[[ssp]], AXES[[ax]][1], AXES[[ax]][2])
  })) |>
  unnest(res)

# Winter temperature, a sensitivity: TraCE21k only (EPOCH-2 is read for summer).
winter <- expand_grid(scenario = FUTURE_SCENARIOS, version = "delta", t0 = T0_GRID) |>
  mutate(
    axes = "bio06",
    definition = "1 own past",
    coverage = map2_dbl(scenario, t0, \(ssp, t0) {
      coverage_exceedance(t0, history$delta, future[[ssp]], "bio06")
    })
  )
curves <- bind_rows(curves, winter)

write_csv(curves, "output/pl2/climatehistory_coverage.csv", append = FALSE)

## Reference: today's pooled NO+EU bog climate ####

# NOT REPORTED: S2 Text defines this hull, but no share is quoted in the manuscript. Kept
# because the definition stands there (ms/shorten/codecheck_climatehistory.md, open points).
# Read off the 250 m frame, not the pixels, because the EU bogs have no TraCE pixel here.
ref_bogs <- mf |> filter(scenario == "current", response == "bog")
reference <- map_dfr(FUTURE_SCENARIOS, \(ssp) tibble(
  scenario = ssp,
  definition = "2 pooled hull",
  coverage = mean(in_hull(
    future[[ssp]]$bio10, future[[ssp]]$bio12, ref_bogs$bio10, ref_bogs$bio12
  ))
))
cat("\nReference: future NO bog pixels inside today's pooled NO+EU bog climate:\n")
print(reference)
write_csv(reference, "output/pl2/climatehistory_reference.csv", append = FALSE)

## Headline ####

cat("\nShare of pixels inside their past, both records, bio10 x bio12:\n")
curves |>
  filter(version %in% c("delta", "epoch2"), axes == "primary", t0 %in% HEADLINE_AGES) |>
  select(version, scenario, definition, t0, coverage) |>
  mutate(coverage = round(coverage, 3)) |>
  pivot_wider(names_from = t0, values_from = coverage, names_prefix = "t0=") |>
  print(n = Inf)

## Per-pixel exceedance ####

pixel_out <- expand_grid(scenario = FUTURE_SCENARIOS, t0 = T0_GRID) |>
  mutate(res = map2(scenario, t0, \(ssp, t0) {
    ex <- function(ver) {
      future[[ssp]]$bio10 - row_max_in(history[[ver]]$bio10, window_mask(t0, history[[ver]]$ages))
    }
    tibble(
      pixel = pixels$pixel,
      exceedance_bio10 = ex("delta"),
      exceedance_bio10_epoch2 = ex("epoch2")
    )
  })) |>
  unnest(res) |>
  left_join(pixels, by = "pixel")
write_csv(pixel_out, "output/pl2/climatehistory_pixels.csv", append = FALSE)

# sessionInfo ####

sessioninfo::session_info()
