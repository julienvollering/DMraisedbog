# Build the manuscript figures and tables ####

# PURPOSE: Draws the static figures and writes the tables used in ms/ms.qmd, from pipeline
# outputs only. Fits nothing and recomputes nothing that the pipeline already reports.
#
# Run from the repository root:
#   Rscript --vanilla ms/make_figures.R
#
# Inputs: output/pl0, output/pl2 (see R/RUNALL.R) and data/DMraisedbog.gpkg; S2 Fig also
# reads the raw Natura 2000 release and the mire-region shapefile under data/.
# Outputs: ms/figures/*.png, ms/tables/*.csv.
#
# It lives under ms/ rather than R/ on purpose: it is part of the manuscript, not of the
# analysis, and R/RUNALL.R's guard would otherwise report it as an unwired script.

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(sf)
library(terra)

FIG_DIR <- "ms/figures"
TBL_DIR <- "ms/tables"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TBL_DIR, showWarnings = FALSE, recursive = TRUE)

GPKG <- "data/DMraisedbog.gpkg"
CRS <- 3035

# Aggregation factor for map rasters: 250 m -> 2 km is plenty for a page-width panel and
# keeps the data frames behind geom_raster to ~100k rows.
AGG <- 8

CLASS_LAB <- c(
  nonpeat = "non-peat",
  otherpeat = "other peatland",
  bog = "raised bog"
)
CLASS_COL <- c(
  "non-peat" = "#b8b8b8",
  "other peatland" = "#7fa8c9",
  "raised bog" = "#2b6a3f",
  "raised bog, future climate" = "#c1462c"
)

# One colour per scenario, in every figure that shows both: amber for the milder SSP1-2.6,
# the red already used for "future climate" for SSP3-7.0. Classes keep CLASS_COL.
SCEN_COL <- c("SSP1-2.6" = "#e0a030", "SSP3-7.0" = "#c1462c")

theme_ms <- theme_minimal(base_size = 9) +
  theme(
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 10),
    legend.key.size = unit(0.8, "lines")
  )
theme_map <- theme_ms +
  theme(
    axis.text = element_blank(),
    axis.title = element_blank(),
    panel.grid = element_blank()
  )

save_fig <- function(p, name, w, h) {
  ggsave(
    file.path(FIG_DIR, paste0(name, ".png")),
    p,
    width = w,
    height = h,
    dpi = 300,
    bg = "white"
  )
  cat("wrote", file.path(FIG_DIR, paste0(name, ".png")), "\n")
}
save_tbl <- function(d, name) {
  write_csv(d, file.path(TBL_DIR, paste0(name, ".csv")), append = FALSE)
  cat("wrote", file.path(TBL_DIR, paste0(name, ".csv")), "\n")
}

numbers <- list()

## Spatial layers ####

countries <- st_read(
  "data/ne_50m_admin_0_countries/ne_50m_admin_0_countries.shp",
  quiet = TRUE
) |>
  st_transform(CRS)
norway <- countries |> filter(ADM0_A3 == "NOR")

domain <- st_read(GPKG, layer = "EU_domain", quiet = TRUE)
footprint <- st_read(GPKG, layer = "nib-lyngstad-footprint", quiet = TRUE) |>
  st_transform(CRS)
projects <- st_read(GPKG, layer = "nib-lyngstad-projects", quiet = TRUE)
bogs <- st_read(GPKG, layer = "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(CRS)
bog_pts <- st_centroid(st_geometry(bogs))
eu_pres <- st_read(GPKG, layer = "Presences_EU", quiet = TRUE) |>
  st_point_on_surface()

no_grid <- rast("output/ar50_250m_land_EPSG3035.tif")
no_bbox <- st_as_sfc(st_bbox(no_grid))

numbers$n_lyngstad_polygons <- nrow(bogs)
numbers$footprint_km2 <- as.numeric(sum(st_area(footprint))) / 1e6
numbers$n_survey_projects <- nrow(projects)
# Presences_EU holds one point per 250 m presence cell (D1), before the land-use screen
numbers$n_eu_presence_cells <- nrow(eu_pres)

## fig-design: the lines of evidence and the temperature axis ####

# A schematic (A) over a data panel (B). B puts everything that is read along bio10 on one axis:
# the training data, the mapped raised bogs now and in 2071-2100, and what each
# cross-validation forest is trained and tested on. Ranges are read from pipeline outputs.
part_d <- read_csv("output/pl2/modeling_frame_regional_partitioned_topfeature.csv",
  col_select = c(dataset, response, bio10, any_of(c("partition", "scenario"))),
  show_col_types = FALSE)
if ("scenario" %in% names(part_d)) part_d <- filter(part_d, scenario == "current")
DS_AXIS <- c(10.5, 21.6)
TRAIN_COL <- "#8c8c8c"
TEST_COL <- "#6a51a3"
ds_rng <- function(d) tibble(lo = min(d$bio10), hi = max(d$bio10))
is_no <- grepl("^no", part_d$dataset, ignore.case = TRUE)
is_bog <- part_d$response == "bog"
stopifnot(any(is_no), any(!is_no), sum(is_bog) == 1864)
ds_bog_max <- max(part_d$bio10[is_bog])

ds_poly <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE)
ds_q <- function(x, label, y, col) {
  tibble(y = y, label = label, lo = quantile(x, 0.1), mid = median(x), hi = quantile(x, 0.9), col = col)
}
ds_train <- bind_rows(
  bind_cols(tibble(y = 19, label = "Raised bogs, Norway", col = CLASS_COL[["raised bog"]]), ds_rng(part_d[is_no & is_bog, ])),
  bind_cols(tibble(y = 18, label = "Raised bogs, Europe", col = CLASS_COL[["raised bog"]]), ds_rng(part_d[!is_no & is_bog, ])),
  bind_cols(tibble(y = 17, label = "Absences, Norway", col = "#b8b8b8"), ds_rng(part_d[is_no & !is_bog, ])),
  bind_cols(tibble(y = 16, label = "Absences, Europe", col = "#b8b8b8"), ds_rng(part_d[!is_no & !is_bog, ]))
)
# "Today" in the blue of fig-skill (SCEN_COL_ALL)
ds_map <- bind_rows(
  ds_q(ds_poly$bio10_current, "Today", 14, "#7a9cc6"),
  ds_q(ds_poly$bio10_mild, "2071\u20132100, SSP1-2.6", 13, SCEN_COL[["SSP1-2.6"]]),
  ds_q(ds_poly$bio10_harsh, "2071\u20132100, SSP3-7.0", 12, SCEN_COL[["SSP3-7.0"]])
)
# Cross-validation: one thin line per forest, the cells it is tested on in colour
ds_part <- read_csv(file.path(TBL_DIR, "tbl_partitions.csv"), show_col_types = FALSE) |>
  arrange(partition)
ds_top <- max(part_d$bio10)
ds_cuts <- sort(unique(as.numeric(sub("^truncation:below-", "", grep(
  "^truncation:below-",
  read_csv("output/pl2/error_profiles_bio10_by_forest.csv", show_col_types = FALSE)$model,
  value = TRUE
)))))
stopifnot(nrow(ds_part) == 5, length(ds_cuts) == 5)
ds_lopo <- tibble(y = 10 - 0.42 * (0:4), lo = c(-Inf, ds_part$axis_min[-1]), hi = c(ds_part$axis_max[-5], ds_top))
ds_trunc <- tibble(y = 7 - 0.42 * (0:4), lo = ds_cuts, hi = ds_top)
ds_cv <- bind_rows(ds_lopo, ds_trunc) |> mutate(lo = pmax(lo, DS_AXIS[1]))
ds_lab <- bind_rows(
  select(ds_train, y, label), select(ds_map, y, label),
  tibble(y = c(mean(ds_lopo$y), mean(ds_trunc$y)), label = c("Leave one partition out\n(5 RFs)", "Warm truncation\n(5 RFs)"))
)
ds_head <- tibble(
  y = c(20, 15, 11),
  label = c("Training data (full range)", "Norwegian raised bogs (middle 80% and median)", "Cross-validation RFs")
)
clip_lo <- function(x) pmax(x, DS_AXIS[1])
p_ds_axis <- ggplot() +
  annotate("rect", xmin = ds_bog_max, xmax = DS_AXIS[2], ymin = 4.7, ymax = 20.5, fill = "#f3f1ee") +
  geom_vline(xintercept = ds_bog_max, colour = "grey35", linewidth = 0.35, linetype = "22") +
  geom_segment(data = ds_train, aes(x = clip_lo(lo), xend = hi, y = y, yend = y, colour = I(col)), linewidth = 2.6) +
  geom_segment(data = ds_map, aes(x = lo, xend = hi, y = y, yend = y, colour = I(col)), linewidth = 2.6) +
  geom_point(data = ds_map, aes(x = mid, y = y, fill = I(col)), shape = 21, size = 2.6, colour = "white", stroke = 0.8) +
  geom_segment(data = ds_cv, aes(x = DS_AXIS[1], xend = ds_top, y = y, yend = y), colour = TRAIN_COL, linewidth = 0.5) +
  # a warm-truncation forest sees nothing warmer than its cutoff; a partition-out forest does
  geom_segment(data = ds_cv, aes(x = lo, xend = hi, y = y, yend = y), colour = TEST_COL, linewidth = 1.7) +
  geom_text(data = ds_lab, aes(x = DS_AXIS[1] - 0.15, y = y, label = label), hjust = 1, size = 2.7, lineheight = 0.9, colour = "grey20") +
  geom_text(data = ds_head, aes(x = DS_AXIS[1] - 4.3, y = y, label = label), hjust = 0, size = 2.8, fontface = "bold", colour = "grey10") +
  annotate("text", x = ds_bog_max + 0.1, y = 20, label = "warmer than any\ntraining raised bog", hjust = 0, vjust = 0.5, size = 2.6, lineheight = 0.9, colour = "grey25") +
  annotate("segment", x = 11.2, xend = 11.6, y = 4.2, yend = 4.2, colour = TRAIN_COL, linewidth = 0.5) +
  annotate("text", x = 11.7, y = 4.2, label = "trained on", hjust = 0, size = 2.6, colour = "grey20") +
  annotate("segment", x = 13.4, xend = 13.8, y = 4.2, yend = 4.2, colour = TEST_COL, linewidth = 1.7) +
  annotate("text", x = 13.9, y = 4.2, label = "tested on", hjust = 0, size = 2.6, colour = "grey20") +
  scale_x_continuous(breaks = seq(12, 20, 2)) +
  coord_cartesian(xlim = DS_AXIS, ylim = c(3.9, 20.5), expand = FALSE, clip = "off") +
  labs(x = "Mean temperature of the warmest quarter, bio10 (\u00b0C)", y = NULL) +
  theme_ms +
  theme(axis.text.y = element_blank(), panel.grid.major.y = element_blank(), plot.margin = margin(18, 6, 4, 150))

# A: the three lines of evidence. Coordinates are in arbitrary units (0-100 wide).
ds_box <- tribble(
  ~xmin, ~xmax, ~ymin, ~ymax, ~fill, ~head, ~body,
  0, 28, 50, 100, "#edf3ee", "Training data", "Raised bog, other peatland and\nnon-peat cells (250 m) in Norway\nand Europe, current climate",
  0, 28, 0, 29, "#edf3ee", "Past climate", "at Norway's raised bogs, from\ntwo Holocene records",
  36, 74, 71, 100, "#f6f6f6", "Climate occupancy (no model)", "How common are raised bogs today\nin the climates the future brings?",
  36, 74, 35.5, 64.5, "#f6f6f6", "Random forest (RF)", "Where will the climate still support\na raised bog? (tested with cross-validation)",
  36, 74, 0, 29, "#f6f6f6", "Climate history (no model)", "Have today's raised bogs already\nlived through such a climate?",
  82, 100, 30, 70, "#fbeeea", "Future climate", "2071\u20132100,\nSSP3-7.0 and\nSSP1-2.6"
)
ds_arrow <- tribble(
  ~x, ~xend, ~y, ~yend,
  28, 35.4, 85, 85,
  28, 35.4, 60, 52,
  28, 35.4, 14.5, 14.5,
  82, 74.6, 63, 80,
  82, 74.6, 50, 50,
  82, 74.6, 37, 20
)
p_ds_flow <- ggplot() +
  geom_segment(data = ds_arrow, aes(x = x, xend = xend, y = y, yend = yend), colour = "grey35", linewidth = 0.4, arrow = arrow(length = unit(0.07, "in"), type = "closed")) +
  geom_rect(data = ds_box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = I(fill)), colour = "grey55", linewidth = 0.3) +
  geom_text(data = ds_box, aes(x = xmin + 1.2, y = ymax - 4.5, label = head), hjust = 0, vjust = 1, size = 2.9, fontface = "bold", colour = "grey10") +
  geom_text(data = ds_box, aes(x = xmin + 1.2, y = ymax - 13, label = body), hjust = 0, vjust = 1, size = 2.6, lineheight = 0.95, colour = "grey20") +
  coord_cartesian(xlim = c(0, 100), ylim = c(-1, 101), expand = FALSE, clip = "off") +
  theme_void() +
  theme(plot.margin = margin(16, 6, 4, 6))

p_design <- wrap_elements(full = p_ds_flow) / wrap_elements(full = p_ds_axis) +
  plot_layout(heights = c(1, 2)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 10))
save_fig(p_design, "fig_design", 7.5, 6.6)

## fig-studyarea ####

# fig-studyarea shows the mapped polygons the Results count: the one polygon with no cell that
# passes the land-use screen is left out, as in the projection summaries.
fig1_ids <- read_csv(
  "output/pl2/scenario_comparison_polygons.csv",
  show_col_types = FALSE
)$ID
bog_pts_fig1 <- bog_pts[fig1_ids]

# A is cropped to the domain and the survey footprint (not all of Norway), so that it can
# be drawn wider and the Norwegian presences in the east show in more detail
bb_a <- st_bbox(st_union(st_union(st_geometry(domain)), st_union(footprint)))
pad <- 60000
p1a <- ggplot() +
  geom_sf(
    data = countries,
    fill = "grey96",
    colour = "grey70",
    linewidth = 0.15
  ) +
  geom_sf(
    data = domain,
    fill = "#dbe7d8",
    colour = "#2b6a3f",
    linewidth = 0.25
  ) +
  geom_sf(
    data = footprint,
    fill = "#f6dccb",
    colour = "#c1462c",
    linewidth = 0.25
  ) +
  geom_sf(data = eu_pres, colour = "#2b6a3f", size = 0.35) +
  geom_sf(data = bog_pts_fig1, colour = "#c1462c", size = 0.35) +
  coord_sf(
    xlim = c(bb_a["xmin"] - pad, bb_a["xmax"] + pad),
    ylim = c(bb_a["ymin"] - pad, bb_a["ymax"] + pad),
    expand = FALSE
  ) +
  labs(title = "A") +
  theme_map

bio10_cur <- rast("output/pl2/scenario_current.tif")[["bio10"]] |>
  aggregate(fact = AGG, fun = "mean", na.rm = TRUE)
bio10_df <- as.data.frame(bio10_cur, xy = TRUE)

p1b <- ggplot() +
  geom_raster(data = bio10_df, aes(x, y, fill = bio10)) +
  scale_fill_viridis_c(option = "magma", name = "bio10 (°C)\n1981-2010") +
  geom_sf(data = footprint, fill = NA, colour = "black", linewidth = 0.3) +
  coord_sf(expand = FALSE) +
  labs(title = "B") +
  theme_map +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.98),
    legend.justification = c(0, 1)
  )

save_fig(p1a + p1b + plot_layout(widths = c(1.9, 1)), "fig_studyarea", 7.5, 6)

## fig-occupancy and S4 Table: climate space and occupancy ####

# The growing-season warmth predictors other than bio10 (Study system: "nearly
# interchangeable"); ms/_setup.R checks that they and bio10 are the six most important
# scenario-dependent predictors for raised bog.
WARMTH_VARS <- c("gst", "gdd0", "gdd5", "gdd10", "ngd10")
mf <- read_csv(
  "output/pl2/modeling_frame_regional.csv",
  col_select = c(
    all_of(WARMTH_VARS),
    "scenario",
    "response",
    "dataset",
    "x",
    "y",
    "bio10",
    "gsp",
    "slope"
  ),
  show_col_types = FALSE
)
train <- mf |> filter(scenario == "current")
future_xy <- mf |> filter(scenario == "future") |> select(x, y, bio10, gsp)

# GUARD: CHELSA's gsp layer stores no-data as 4294967295 (x 0.1 on read = 4.29e8) where the
# growing season has zero length. pl0_collatePredictors.R now masks that sentinel and
# stops on implausible values, so the counts below should be zero (they are written to
# study_numbers.csv and ms.qmd refuses to render if they are not). The filter on the
# scatter is kept as a second guard.
# Same bound as MAX_PLAUSIBLE["gsp"] in R/config.R. The wettest real cells are ~6,000 mm.
GSP_MAX_PLAUSIBLE <- 1e5
numbers$gsp_nodata_rows_training <- sum(train$gsp > GSP_MAX_PLAUSIBLE)
numbers$gsp_nodata_rows_future <- sum(future_xy$gsp > GSP_MAX_PLAUSIBLE)
future_bog <- train |>
  filter(response == "bog", dataset == "NO") |>
  select(x, y) |>
  inner_join(future_xy, by = c("x", "y"))

# Frame-derived numbers quoted in the manuscript text.
bog_tr <- train |> filter(response == "bog")
bio10_summary <- function(d) {
  c(min = min(d$bio10), med = median(d$bio10), max = max(d$bio10))
}
numbers$no_bog_bio10_min <- bio10_summary(bog_tr |> filter(dataset == "NO"))[[
  "min"
]]
numbers$no_bog_bio10_median <- bio10_summary(
  bog_tr |> filter(dataset == "NO")
)[["med"]]
numbers$no_bog_bio10_max <- bio10_summary(bog_tr |> filter(dataset == "NO"))[[
  "max"
]]
numbers$eu_bog_bio10_min <- bio10_summary(bog_tr |> filter(dataset == "EU"))[[
  "min"
]]
numbers$eu_bog_bio10_max <- bio10_summary(bog_tr |> filter(dataset == "EU"))[[
  "max"
]]
numbers$no_train_bio10_max <- max(train$bio10[train$dataset == "NO"])
numbers$eu_absence_bio10_max <- max(train$bio10[
  train$dataset == "EU" & train$response != "bog"
])
numbers$bio10_cor_warmth_min <- min(vapply(
  WARMTH_VARS,
  function(v) cor(train$bio10, train[[v]], method = "spearman"),
  numeric(1)
))
numbers$pooled_bog_bio10_max <- max(bog_tr$bio10)
numbers$future_bog_bio10_min <- min(future_bog$bio10)
numbers$future_bog_bio10_median <- median(future_bog$bio10)
numbers$future_bog_bio10_max <- max(future_bog$bio10)
numbers$future_bog_share_above_pooled_bog_max <-
  mean(future_bog$bio10 > max(bog_tr$bio10))
otherpeat <- train |> filter(response == "otherpeat")
numbers$otherpeat_flat_share_NO <- mean(
  otherpeat$slope[otherpeat$dataset == "NO"] < 1
)
numbers$otherpeat_flat_share_EU <- mean(
  otherpeat$slope[otherpeat$dataset == "EU"] < 1
)

set.seed(42)
bg <- train |>
  filter(response != "bog") |>
  group_by(response) |>
  slice_sample(n = 15000) |>
  ungroup() |>
  mutate(group = unname(CLASS_LAB[response]))

# Panel A splits the raised bogs by block (JV, 2026-12-14), so that today's Norwegian bogs
# (dark green) can be followed to their 2071-2100 climate (red) along faint lines; the
# European bogs are light green. Other figures keep CLASS_COL.
COL_2A <- c(
  "non-peat" = CLASS_COL[["non-peat"]],
  "other peatland" = CLASS_COL[["other peatland"]],
  "raised bog, Europe" = "#8fc29b",
  "raised bog, Norway" = "#1f4d2d",
  "raised bog, Norway, future climate" = CLASS_COL[[
    "raised bog, future climate"
  ]]
)
no_bog_now <- train |>
  filter(response == "bog", dataset == "NO") |>
  select(x, y, bio10, gsp)
bog_moves <- no_bog_now |>
  inner_join(future_xy, by = c("x", "y"), suffix = c("", "_fut"))

pts <- bind_rows(
  bg,
  train |>
    filter(response == "bog", dataset == "EU") |>
    mutate(group = "raised bog, Europe"),
  no_bog_now |> mutate(group = "raised bog, Norway"),
  future_bog |> mutate(group = "raised bog, Norway, future climate")
) |>
  mutate(group = factor(group, levels = names(COL_2A))) |>
  filter(gsp <= GSP_MAX_PLAUSIBLE)

p2a <- ggplot(pts, aes(bio10, gsp, colour = group)) +
  geom_segment(
    data = bog_moves,
    aes(x = bio10, y = gsp, xend = bio10_fut, yend = gsp_fut),
    inherit.aes = FALSE,
    colour = COL_2A[["raised bog, Norway, future climate"]],
    alpha = 0.04,
    linewidth = 0.25
  ) +
  geom_point(
    data = ~ filter(.x, group %in% c("non-peat", "other peatland")),
    size = 0.25,
    alpha = 0.25
  ) +
  geom_point(
    data = ~ filter(.x, !group %in% c("non-peat", "other peatland")),
    size = 0.45,
    alpha = 0.75
  ) +
  geom_vline(xintercept = c(14, 16, 18), linetype = 3, colour = "grey40") +
  geom_hline(yintercept = c(500, 650), linetype = 3, colour = "grey40") +
  scale_colour_manual(values = COL_2A, name = NULL) +
  coord_cartesian(ylim = c(0, quantile(pts$gsp, 0.999))) +
  guides(
    colour = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 2)
  ) +
  labs(
    title = "A",
    x = "Mean temperature of the warmest quarter, bio10 (°C)",
    y = "Growing-season precipitation, gsp (mm)"
  ) +
  theme_ms +
  theme(legend.position = "bottom")

# Per block and design-weighted since spec diff P3 (pl2_exploreOccupancy.R): `prevalence`
# is the weighted share of landscape cells that are bog, `prevalence_sampled` the share as
# drawn. The blocks are not on one scale; the figure draws Europe only (below), the table
# keeps both.
occ <- read_csv("output/pl2/occupancy_grid.csv", show_col_types = FALSE) |>
  mutate(
    dataset = factor(
      dataset,
      levels = c("NO", "EU"),
      labels = c("Norway", "Europe")
    ),
    temp_band = factor(temp_band, levels = c("<14", "14-16", "16-18", ">18")),
    moist_band = factor(
      moist_band,
      levels = c("dry <500", "mid 500-650", "wet >650"),
      labels = c("< 500", "500-650", "> 650")
    )
  )

# Panels B and C show the European block only (JV, 2026-12-14): the claim is read within Europe,
# since Norway does not reach 18 °C, and the blocks' prevalences are not on one scale (each
# is weighted to its own landscape), so a shared fill scale washed Europe's grid out.
# Norway's numbers stay in tbl_occupancy.
occ_eu <- occ |>
  filter(dataset == "Europe") |>
  mutate(xi = as.integer(temp_band), yi = as.integer(moist_band))
# GUARD: every future raised-bog cell must land in a cell of the European grid.
stopifnot(abs(sum(occ_eu$pct_future_bog) - 100) < 0.5)

# Two small grids on the same bands, one variable each (JV, 2026-12-14): B the European
# prevalence of raised bog (green), C where the future (SSP3-7.0) Norwegian raised-bog
# cells land (red). The eye compares positions; no outlines or label boxes. Text is white on
# dark tiles, dark on light ones.
RED <- CLASS_COL[["raised bog, future climate"]]
occ_eu <- occ_eu |>
  mutate(
    frac = paste(n_bog, "of", prettyNum(n_train, big.mark = ",")),
    pf = pct_future_bog / 100,
    share = case_when(
      n_future_bog == 0 ~ "",
      pct_future_bog < 1 ~ "<1%",
      .default = sprintf("%.0f%%", pct_future_bog)
    )
  )

occ_grid <- function(fill, label, low_high, fill_lab, fill_name, title, xlab) {
  ggplot(occ_eu, aes(xi, yi)) +
    geom_tile(aes(fill = {{ fill }}), colour = "white", linewidth = 0.6) +
    geom_text(
      aes(label = {{ label }}, colour = {{ fill }} > 0.6 * max({{ fill }})),
      size = 2.3
    ) +
    scale_colour_manual(
      values = c(`TRUE` = "white", `FALSE` = "grey15"),
      guide = "none"
    ) +
    scale_fill_gradient(
      low = "#f7f7f7",
      high = low_high,
      labels = fill_lab,
      name = fill_name
    ) +
    guides(
      fill = guide_colourbar(
        title.position = "top",
        title.hjust = 0.5,
        barwidth = unit(3, "cm"),
        barheight = unit(0.3, "cm")
      )
    ) +
    scale_x_continuous(
      breaks = 1:4,
      labels = levels(occ_eu$temp_band),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      breaks = 1:3,
      labels = levels(occ_eu$moist_band),
      expand = c(0, 0)
    ) +
    labs(
      title = title,
      x = xlab,
      y = "Growing-season precipitation, gsp (mm)"
    ) +
    theme_ms +
    theme(panel.grid = element_blank(), legend.position = "bottom")
}

p2b <- occ_grid(
  prevalence,
  frac,
  CLASS_COL[["raised bog"]],
  scales::label_percent(0.01),
  "raised-bog prevalence, Europe",
  "B",
  NULL
) +
  theme(axis.text.x = element_blank())
p2c <- occ_grid(
  pf,
  share,
  RED,
  scales::label_percent(),
  "share of today's raised-bog cells",
  "C",
  "Mean temperature of the warmest quarter, bio10 (°C)"
)

save_fig(
  p2a +
    p2b +
    p2c +
    plot_layout(
      design = "AB\nAC",
      widths = c(1.15, 1),
      axis_titles = "collect"
    ),
  "fig_occupancy",
  7.5,
  5.6
)

save_tbl(
  occ |>
    transmute(
      block = dataset,
      bio10_band = temp_band,
      gsp_band = moist_band,
      n_cells = n_train,
      n_bog = n_bog,
      prevalence_pct = signif(100 * prevalence, 3),
      prevalence_sampled_pct = round(100 * prevalence_sampled, 2),
      n_future_bog = n_future_bog,
      future_bog_pct = round(pct_future_bog, 1)
    ),
  "tbl_occupancy"
)

## Author check: where the warm (bio10 > 18) evidence lies ####

# For the authors, not the manuscript (JV, 2026-12-14): verifies the place names in
# Results ("the Massif Central, Jura, Alpine foothills and the Bohemian belt") and the
# one-degree-square counts read from output/pl2/occupancy_warm_evidence_cells.csv
# (written by R/pl2_exploreOccupancy.R). Written to ms/checks/.
CHECK_DIR <- "ms/checks"
dir.create(CHECK_DIR, showWarnings = FALSE, recursive = TRUE)

warm_sf <- train |>
  filter(bio10 > 18) |>
  st_as_sf(coords = c("x", "y"), crs = CRS) |>
  st_transform(4326)
warm_ll <- warm_sf |>
  mutate(
    lon = st_coordinates(warm_sf)[, 1],
    lat = st_coordinates(warm_sf)[, 2]
  ) |>
  st_drop_geometry()
sq <- warm_ll |>
  count(sq_lon = floor(lon), sq_lat = floor(lat), sort = TRUE) |>
  mutate(rank = row_number())

towns <- tribble(
  ~name              , ~lon  , ~lat  ,
  "Clermont-Ferrand" ,  3.08 , 45.78 ,
  "Le Puy"           ,  3.88 , 45.04 ,
  "Lyon"             ,  4.84 , 45.76 ,
  "Bourg-en-Bresse"  ,  5.23 , 46.21 ,
  "Dijon"            ,  5.04 , 47.32 ,
  "Besançon"         ,  6.02 , 47.24 ,
  "Geneva"           ,  6.14 , 46.20 ,
  "Grenoble"         ,  5.72 , 45.19 ,
  "Munich"           , 11.58 , 48.14 ,
  "Innsbruck"        , 11.40 , 47.27 ,
  "Salzburg"         , 13.05 , 47.80 ,
  "Passau"           , 13.46 , 48.57 ,
  "Linz"             , 14.29 , 48.31 ,
  "České Budějovice" , 14.47 , 48.97 ,
  "Vienna"           , 16.37 , 48.21
)

countries <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf")
dom_poly <- st_transform(domain, 4326)
terrain <- rast("output/pl0/eu_terrain_250m.tif")[["elevation"]]

warm_window <- function(xlim, ylim, title) {
  bb <- st_bbox(
    c(xmin = xlim[1], xmax = xlim[2], ymin = ylim[1], ymax = ylim[2]),
    crs = 4326
  ) |>
    st_as_sfc() |>
    st_transform(CRS)
  dem <- terrain |>
    crop(vect(bb)) |>
    aggregate(8, na.rm = TRUE) |>
    project("EPSG:4326") |>
    as.data.frame(xy = TRUE)
  ggplot() +
    geom_raster(data = dem, aes(x, y, fill = elevation)) +
    scale_fill_gradient(
      low = "grey97",
      high = "grey35",
      name = "elevation (m)"
    ) +
    geom_sf(
      data = dom_poly,
      fill = NA,
      colour = "#2b6a3f",
      linewidth = 0.4,
      linetype = 2
    ) +
    geom_sf(data = countries, fill = NA, colour = "grey20", linewidth = 0.3) +
    geom_point(
      data = warm_ll,
      aes(lon, lat, colour = CLASS_LAB[response]),
      size = 0.15,
      alpha = 0.6
    ) +
    geom_point(
      data = filter(warm_ll, response == "bog"),
      aes(lon, lat),
      shape = 4,
      size = 3,
      stroke = 1.2,
      colour = "#c1462c"
    ) +
    geom_label(
      data = sq,
      aes(sq_lon + 0.5, sq_lat + 0.5, label = sprintf("#%d: %d", rank, n)),
      size = 2.3,
      alpha = 0.7,
      linewidth = 0
    ) +
    geom_point(
      data = towns,
      aes(lon, lat),
      shape = 21,
      fill = "white",
      size = 1.6
    ) +
    geom_text(
      data = towns,
      aes(lon, lat, label = name),
      size = 2.4,
      vjust = -0.8
    ) +
    scale_colour_manual(values = CLASS_COL[1:3], name = NULL) +
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    scale_x_continuous(breaks = seq(floor(xlim[1]), ceiling(xlim[2]))) +
    scale_y_continuous(breaks = seq(floor(ylim[1]), ceiling(ylim[2]))) +
    coord_sf(xlim = xlim, ylim = ylim, expand = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_ms +
    theme(
      panel.grid.major = element_line(colour = "grey50", linewidth = 0.2),
      panel.ontop = TRUE,
      panel.background = element_rect(fill = NA, colour = NA)
    )
}

p_chk <- warm_window(c(1.5, 7.5), c(44.2, 47.8), "West") +
  warm_window(c(10.5, 17), c(46.8, 49.5), "East") +
  plot_layout(ncol = 1, guides = "collect") +
  plot_annotation(
    title = sprintf(
      "Training cells with bio10 > 18 °C (n = %s; raised bog = red cross)",
      prettyNum(nrow(warm_ll), big.mark = ",")
    ),
    subtitle = paste(
      "Labels: rank and number of cells in each one-degree square;\n",
      "dashed green = European absence domain; grid = whole degrees"
    )
  )
ggsave(
  file.path(CHECK_DIR, "warm_evidence_map.png"),
  p_chk,
  width = 9,
  height = 10,
  dpi = 200,
  bg = "white"
)
cat("wrote", file.path(CHECK_DIR, "warm_evidence_map.png"), "\n")

## Fig: climate history of today's bogs against the future ####

# From R/pl2_exploreClimateHistory.R. Two independent records of
# the bogs' past, run in parallel and never blended (plan 3.9): TraCE21k (a transient climate
# simulation, centennial) and EPOCH-2 (a pollen-based reconstruction, millennial). Both are
# placed on the CHELSA 1981-2010 baseline with the observed summer warming from each record's
# own present (Berkeley Earth). The future is CHELSA GFDL-ESM4 2071-2100 at the 614 TraCE
# pixels holding the Norwegian bog cells.
#
# t0 is the unknown age at which a bog became a bog. The band is a reading of the literature
# (plan 3.7a, revised with JV 2026-10-07): dated Norwegian ombrotrophic onsets run from
# 6.4-5.9 ka at the centre of Sellevollmyra to after 2 ka at a Lofoten margin, and lateral
# expansion makes most of a bog's present area younger than its oldest date. Shown as a fog
# over implausible bog ages; nothing is computed from it except the band-edge table columns.
T0_BAND <- c(2, 6)
T0_OUTER <- c(1, 8)

SCEN_LAB <- c(ssp370 = "SSP3-7.0", ssp126 = "SSP1-2.6")
SCEN_COL <- c("SSP3-7.0" = "#c1462c", "SSP1-2.6" = "#e39a3b")
REC_LAB <- c(delta = "TraCE21k (model)", epoch2 = "EPOCH-2 (pollen)")
REC_COL <- c(delta = "#2b6a3f", epoch2 = "#3b5f99")

ch_series <- read_csv(
  "output/pl2/climatehistory_series.csv",
  show_col_types = FALSE
)
ch_future <- read_csv(
  "output/pl2/climatehistory_future.csv",
  show_col_types = FALSE
) |>
  mutate(scenario = factor(SCEN_LAB[scenario], levels = SCEN_LAB))
ch_cov <- read_csv(
  "output/pl2/climatehistory_coverage.csv",
  show_col_types = FALSE
) |>
  mutate(scenario = factor(SCEN_LAB[scenario], levels = SCEN_LAB))
ch_pix <- read_csv(
  "output/pl2/climatehistory_pixels.csv",
  show_col_types = FALSE
) |>
  mutate(scenario = factor(SCEN_LAB[scenario], levels = SCEN_LAB))
ch_htm <- read_csv(
  "output/pl2/climatehistory_htm_anomaly.csv",
  show_col_types = FALSE
)
ch_baseline <- read_csv(
  "output/pl2/climatehistory_baseline_offsets.csv",
  show_col_types = FALSE
)

# Assumed bog age is shown as a white fog over the parts of an age axis that rest on
# implausible bog ages, the same in both panels: full weight inside T0_BAND, fading to the
# T0_OUTER edges and further beyond them. The fog is drawn over the data as thin white
# strips whose opacity is 1 - weight.
ch_weight <- function(t) {
  approx(
    c(0, T0_OUTER[1], T0_BAND[1], T0_BAND[2], T0_OUTER[2], 10),
    c(0.12, 0.35, 1, 1, 0.35, 0.12),
    xout = t,
    rule = 2
  )$y
}
ch_fog <- function(from, to, step = 0.05) {
  x0 <- seq(from, to - step, by = step)
  w <- ch_weight(pmin(pmax(x0 + step / 2, 0), 10))
  annotate(
    "rect",
    xmin = x0,
    xmax = x0 + step,
    ymin = -Inf,
    ymax = Inf,
    fill = "white",
    alpha = 1 - w
  )
}
ch_label <- function(x, y, label, colour = "grey45", fontface = "italic", ...) {
  annotate(
    "text",
    x = x,
    y = y,
    label = label,
    size = 2.4,
    colour = colour,
    fontface = fontface,
    lineheight = 0.9,
    ...
  )
}

### Panel A: warmest-quarter temperature through time ####

# Only the OLD end is fogged here. The x-axis is the age of the climate, not of the bog: the
# last 2 ka were lived through by every bog, young or old, so they keep full weight; climate
# older than 6 ka was lived through only by bogs at least that old.
ch_trace <- ch_series |> filter(record == "delta")
ch_band <- ch_trace |>
  group_by(age_ka) |>
  summarise(
    q05 = quantile(bio10, 0.05),
    med = median(bio10),
    q95 = quantile(bio10, 0.95),
    .groups = "drop"
  )
# EPOCH-2: per-slice median over the pixels, with the median of the pixels' own +/- 1 SE. Its
# 11 and 12 ka slices cover only part of the pixels and lie beyond the panel's 10 ka axis.
ch_epoch <- ch_series |>
  filter(record == "epoch2", age_ka <= 10) |>
  group_by(age_ka) |>
  summarise(med = median(bio10), se = median(bio10_se), .groups = "drop")
ch_fut_band <- ch_future |>
  group_by(scenario) |>
  summarise(
    q05 = quantile(bio10, 0.05),
    med = median(bio10),
    q95 = quantile(bio10, 0.95),
    .groups = "drop"
  ) |>
  mutate(x = c(-0.55, -1.15)[as.integer(scenario)])

# The "few bogs this ..." labels sit at the same relative height in both panels: a fraction of
# each panel's data range (panel B runs 0-1).
CH_LABEL_REL <- 0.53
ch_a_range <- range(
  ch_trace$bio10,
  ch_fut_band$q05,
  ch_fut_band$q95,
  ch_epoch$med - ch_epoch$se,
  ch_epoch$med + ch_epoch$se
)
ch_a_label_y <- ch_a_range[1] + CH_LABEL_REL * diff(ch_a_range)

p_ch_a <- ggplot() +
  geom_line(
    data = ch_trace,
    aes(age_ka, bio10, group = pixel),
    colour = REC_COL[["delta"]],
    alpha = 0.03,
    linewidth = 0.2
  ) +
  geom_ribbon(
    data = ch_band,
    aes(age_ka, ymin = q05, ymax = q95),
    fill = REC_COL[["delta"]],
    alpha = 0.25
  ) +
  geom_line(
    data = ch_band,
    aes(age_ka, med),
    colour = REC_COL[["delta"]],
    linewidth = 0.7
  ) +
  geom_line(
    data = ch_epoch,
    aes(age_ka, med),
    colour = REC_COL[["epoch2"]],
    linewidth = 0.4,
    linetype = 2
  ) +
  geom_errorbar(
    data = ch_epoch,
    aes(age_ka, ymin = med - se, ymax = med + se),
    colour = REC_COL[["epoch2"]],
    width = 0.15,
    linewidth = 0.4
  ) +
  geom_point(
    data = ch_epoch,
    aes(age_ka, med),
    colour = REC_COL[["epoch2"]],
    shape = 17,
    size = 1.8
  ) +
  ch_fog(T0_BAND[2], 10.1) +
  ch_label(9, ch_a_label_y, "few bogs\nthis old") +
  ch_label(
    4.5,
    min(ch_band$q05) - 0.45,
    REC_LAB[["delta"]],
    colour = REC_COL[["delta"]],
    fontface = "plain"
  ) +
  ch_label(
    6.5,
    max(ch_epoch$med + ch_epoch$se) + 0.35,
    REC_LAB[["epoch2"]],
    colour = REC_COL[["epoch2"]],
    fontface = "plain"
  ) +
  geom_linerange(
    data = ch_fut_band,
    aes(x, ymin = q05, ymax = q95, colour = scenario),
    linewidth = 1.6,
    show.legend = FALSE
  ) +
  geom_point(
    data = ch_fut_band,
    aes(x, med, colour = scenario),
    size = 1.6,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = -0.85,
    y = min(ch_fut_band$q05) - 0.35,
    label = "2071-\n2100",
    size = 2.3,
    lineheight = 0.85
  ) +
  scale_x_reverse(
    breaks = 0:10,
    limits = c(10.2, -1.45),
    expand = expansion(add = 0.1)
  ) +
  scale_colour_manual(values = SCEN_COL, name = NULL) +
  labs(
    title = "A",
    x = "Time (ka)",
    y = "Mean temperature of the warmest quarter, bio10 (°C)"
  ) +
  theme_ms +
  theme(legend.position = "bottom")

### Panel B: share of bog pixels facing an unprecedented climate ####

# 100% minus the pooled-hull coverage: the share of bog pixels whose future climate lies
# outside the bio10 x bio12 range that any bog has lived through since t0. Flipped so that
# higher is worse, as in panel A. The per-pixel, temperature-only "own past" measure stays in
# the table. Points rather than lines: t0 is a grid of assumptions, not a time series. Both
# ends are fogged here, because the x-axis IS the assumed bog age.
ch_unprec <- ch_cov |>
  filter(
    version %in% names(REC_LAB),
    axes == "primary",
    definition == "2 pooled hull"
  ) |>
  mutate(
    unprecedented = 1 - coverage,
    record = factor(REC_LAB[version], levels = REC_LAB)
  )

ch_at <- function(scen, t0) {
  ch_unprec |>
    filter(scenario == scen, .data$t0 == .env$t0) |>
    pull(unprecedented)
}
ch_pct_range <- function(v) {
  r <- round(100 * range(v))
  if (r[1] == r[2]) sprintf("%d%%", r[1]) else sprintf("%d-%d%%", r[1], r[2])
}
# SSP3-7.0 is read at the OLD edge of the plausible range (the strongest claim: even bogs this
# old have not lived through it); SSP1-2.6 at the top of the core range, with a bracket
# spanning the two records' points, because the quoted range IS the gap between them.
ch_t0_370 <- T0_OUTER[2]
ch_t0_126 <- T0_BAND[2] # the old edge of the core band, the value the Results quote
ch_370 <- ch_at("SSP3-7.0", ch_t0_370)
ch_126 <- ch_at("SSP1-2.6", ch_t0_126)
ch_brk_x <- ch_t0_126 - 0.28 # reversed axis: smaller t0 is to the right of the points
ch_brk_tick <- 0.12

p_ch_b <- ggplot(ch_unprec, aes(t0, unprecedented)) +
  geom_point(aes(colour = scenario, shape = record), size = 1.9, stroke = 0.6) +
  ch_fog(-0.3, 10.3) +
  ch_label(9.2, CH_LABEL_REL, "few bogs\nthis old") +
  ch_label(0.5, CH_LABEL_REL, "few bogs\nthis young") +
  annotate(
    "segment",
    x = ch_t0_370 - 1.7,
    xend = ch_t0_370 - 0.05,
    y = 0.81,
    yend = min(ch_370) - 0.02,
    linewidth = 0.3,
    arrow = arrow(length = unit(0.12, "cm"))
  ) +
  annotate(
    "text",
    x = ch_t0_370 - 2.5,
    y = 0.80,
    hjust = 0.5,
    vjust = 1,
    size = 2.4,
    lineheight = 0.9,
    label = sprintf(
      "Under SSP3-7.0, %s of bog pixels\nface a climate unprecedented\nfor any bog pixel in the last %d ka",
      ch_pct_range(ch_370),
      ch_t0_370
    )
  ) +
  # Bracket: a vertical bar between the two records' points with ticks towards them, and a
  # leader to the label in the empty lower right.
  annotate(
    "segment",
    x = ch_brk_x,
    xend = ch_brk_x,
    y = min(ch_126),
    yend = max(ch_126),
    linewidth = 0.3
  ) +
  annotate(
    "segment",
    x = ch_brk_x,
    xend = ch_brk_x + ch_brk_tick,
    y = range(ch_126),
    yend = range(ch_126),
    linewidth = 0.3
  ) +
  annotate(
    "segment",
    x = ch_brk_x,
    xend = 4.5,
    y = mean(ch_126),
    yend = 0.152,
    linewidth = 0.3
  ) +
  annotate(
    "text",
    x = 2.2,
    y = 0.225,
    hjust = 0.5,
    vjust = 1,
    size = 2.4,
    lineheight = 0.9,
    label = sprintf(
      "Under SSP1-2.6, %s\nof bog pixels face a climate\nunprecedented for any bog\npixel in the last %d ka",
      ch_pct_range(ch_126),
      ch_t0_126
    )
  ) +
  scale_x_reverse(breaks = 0:10, expand = expansion(add = 0.3)) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = SCEN_COL, name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  guides(
    colour = guide_legend(
      order = 1,
      override.aes = list(size = 2.5, shape = 15)
    ),
    shape = guide_legend(order = 2, override.aes = list(size = 2))
  ) +
  labs(
    title = "B",
    x = "Assumed bog age (fen-to-bog transition), t0 (ka)",
    y = "Bog pixels facing an unprecedented climate"
  ) +
  theme_ms +
  theme(legend.position = "bottom")

save_fig(
  p_ch_a +
    p_ch_b +
    plot_layout(widths = c(1.15, 1), guides = "collect") &
    theme(legend.position = "bottom"),
  "fig_climatehistory",
  7.5,
  4.2
)

### Table: unprecedented share at the band edges ####

# Same flip as panel B: % of bog pixels whose future climate lies outside the past range.
ch_tbl_t0 <- c(
  0,
  T0_OUTER[1],
  T0_BAND[1],
  mean(T0_BAND),
  T0_BAND[2],
  T0_OUTER[2],
  10
)
ch_rows <- tribble(
  ~version , ~axes     , ~definition        , ~measure                                                     ,
  "delta"  , "primary" , "2 pooled hull"    , "TraCE21k: outside any bog's past (bio10 x bio12)"           ,
  "epoch2" , "primary" , "2 pooled hull"    , "EPOCH-2: outside any bog's past (bio10 x bio12)"            ,
  "delta"  , "primary" , "1 own past"       , "TraCE21k: warmer than its own past (bio10)"                 ,
  "epoch2" , "primary" , "1 own past"       , "EPOCH-2: warmer than its own past (bio10)"                  ,
  "delta"  , "primary" , "3 pooled density" , "sensitivity, TraCE21k: outside 95% density region"          ,
  "epoch2" , "primary" , "3 pooled density" , "sensitivity, EPOCH-2: outside 95% density region"           ,
  "delta"  , "bio18"   , "2 pooled hull"    , "sensitivity, TraCE21k: hull on bio10 x bio18"               ,
  "raw"    , "primary" , "2 pooled hull"    , "sensitivity, raw TraCE21k: hull"                            ,
  "delta"  , "bio06"   , "1 own past"       , "sensitivity, TraCE21k: winter (bio06) warmer than own past"
)
ch_tbl_cov <- ch_cov |>
  inner_join(ch_rows, by = c("version", "axes", "definition")) |>
  filter(t0 %in% ch_tbl_t0) |>
  transmute(scenario, measure, t0, value = round(100 * (1 - coverage), 1))
ch_tbl_exc <- ch_pix |>
  filter(t0 %in% ch_tbl_t0) |>
  group_by(scenario, t0) |>
  summarise(
    `TraCE21k: median exceedance of warmest past slice, bio10 (°C)` = round(
      median(exceedance_bio10),
      1
    ),
    `EPOCH-2: median exceedance of warmest past slice, bio10 (°C)` = round(
      median(exceedance_bio10_epoch2),
      1
    ),
    .groups = "drop"
  ) |>
  pivot_longer(-c(scenario, t0), names_to = "measure", values_to = "value")
ch_tbl <- bind_rows(ch_tbl_cov, ch_tbl_exc) |>
  mutate(
    measure = factor(
      measure,
      levels = c(ch_rows$measure, unique(ch_tbl_exc$measure))
    )
  ) |>
  arrange(scenario, measure, t0) |>
  pivot_wider(names_from = t0, values_from = value, names_prefix = "t0_")
save_tbl(ch_tbl, "tbl_climatehistory")

### Numbers for the text ####

numbers$ch_n_pixels <- n_distinct(ch_pix$pixel)
numbers$ch_n_gcm_cells <- n_distinct(ch_pix$gcm_cell)
numbers$ch_n_no_icefree <- sum(
  distinct(ch_pix, pixel, icefree_ka)$icefree_ka == 0
)
numbers$ch_t0_band_lo <- T0_BAND[1]
numbers$ch_t0_band_hi <- T0_BAND[2]
numbers$ch_t0_outer_lo <- T0_OUTER[1]
numbers$ch_t0_outer_hi <- T0_OUTER[2]
numbers$ch_ssp126_t0_annot <- ch_t0_126
numbers$ch_ssp370_t0_annot <- ch_t0_370
numbers$ch_htm_trace_bio10_mean <- ch_htm$median_htm_mean_minus_t20[
  ch_htm$variable == "bio10"
]
numbers$ch_htm_epoch2_jja_max <- ch_htm$median_htm_max_minus_t20[grepl(
  "EPOCH-2",
  ch_htm$variable
)]
numbers$ch_D_epoch2_median <- median(ch_baseline$D_epoch2)
numbers$ch_D_trace_median <- median(ch_baseline$D_trace)
for (ssp in names(SCEN_LAB)) {
  lab <- SCEN_LAB[[ssp]]
  for (rec in names(REC_LAB)) {
    u <- ch_unprec |> filter(scenario == lab, version == rec)
    key <- paste0("ch_", ssp, "_", rec)
    numbers[[paste0(key, "_unprec_band_lo")]] <- u$unprecedented[
      u$t0 == T0_BAND[1]
    ]
    numbers[[paste0(key, "_unprec_band_hi")]] <- u$unprecedented[
      u$t0 == T0_BAND[2]
    ]
    # the t0 the figure annotates for this scenario, and the lowest share inside the outer range
    numbers[[paste0(key, "_unprec_annot")]] <- u$unprecedented[
      u$t0 == numbers[[paste0("ch_", ssp, "_t0_annot")]]
    ]
    numbers[[paste0(key, "_unprec_min_outer")]] <- min(u$unprecedented[
      u$t0 <= T0_OUTER[2]
    ])
  }
  if (ssp == "ssp126") {
    # how thin the precedent is at the old edge of the core band: outside the 95% density region
    # of the pooled past, and warmer than the pixel's own past
    for (rec in names(REC_LAB)) {
      cv <- ch_cov |>
        filter(scenario == lab, version == rec, axes == "primary", t0 == T0_BAND[2])
      key <- paste0("ch_", ssp, "_", rec, "_unprec_band_hi_")
      numbers[[paste0(key, "density")]] <- 1 - cv$coverage[cv$definition == "3 pooled density"]
      numbers[[paste0(key, "own")]] <- 1 - cv$coverage[cv$definition == "1 own past"]
    }
  }
  # sensitivities at the old edge of the core band (guarded in _setup.R; S7 Table carries the full grid)
  sens <- ch_cov |> filter(scenario == lab, t0 == T0_BAND[2])
  numbers[[paste0("ch_", ssp, "_raw_unprec_band_hi")]] <-
    1 -
    sens$coverage[
      sens$version == "raw" &
        sens$axes == "primary" &
        sens$definition == "2 pooled hull"
    ]
  numbers[[paste0("ch_", ssp, "_bio18_unprec_band_hi")]] <-
    1 -
    sens$coverage[
      sens$version == "delta" &
        sens$axes == "bio18" &
        sens$definition == "2 pooled hull"
    ]
}

## fig-skill, S3 Fig and S5 Table: skill along bio10 ####

# Skill is computed within each cross-validation forest and then averaged
# The axis is absolute bio10, in 0.25 C bins: each forest's
# value is a point, the plain mean over the forests in the bin the line (no smoother, no
# band). The forests are the warm-truncation arm (beyond the forest's warmest training bog)
# and the leave-one-partition-out folds holding out an interior partition (inside it).
ep <- readRDS("output/pl2/error_profiles.rds")
stopifnot(
  ep$cv_arm == "truncation",
  ep$offset_ref == "edge",
  ep$aoa_arm == "lopo",
  "main" %in% ep$bio10_bins$forests
)
axis_ref <- ep$axis_ref_production # bio10 of the warmest training raised bog

rel_fut <- rast("output/pl2/reliability_future.tif")
rel_cur <- rast("output/pl2/reliability_current.tif")
rel_mild <- rast("output/pl2/reliability_future_ssp126.tif")
# Guard against reading a raster that pl2_mapReliability.R is still writing.
stopifnot(
  as.numeric(global(rel_fut[["offset"]], "notNA")) > 0,
  as.numeric(global(rel_cur[["offset"]], "notNA")) > 0,
  as.numeric(global(rel_mild[["offset"]], "notNA")) > 0,
  identical(names(rel_fut), c("DI", "offset", "aoa"))
)
poly_offset <- function(r) {
  terra::extract(r[["offset"]], vect(bogs), fun = mean, na.rm = TRUE)$offset
}
lyng_off_fut <- poly_offset(rel_fut)
lyng_off_cur <- poly_offset(rel_cur)
lyng_off_mild <- poly_offset(rel_mild)

numbers$axis_ref_edge_bio10 <- axis_ref
numbers$lyngstad_share_beyond_edge <- mean(lyng_off_fut > 0, na.rm = TRUE)
numbers$lyngstad_share_beyond_edge_mild <- mean(lyng_off_mild > 0, na.rm = TRUE)
# Warmer than the interior folds test (their bins end at 16 C) under SSP1-2.6.
numbers$lyngstad_share_above16_mild <- mean(lyng_off_mild + axis_ref > 16, na.rm = TRUE)
# Polygons with no cell in the projection domain have no offset (one, with no cell that
# passes the land-use screen); the offsets cover the same polygons as the scenario table.
numbers$n_polygons_offset <- sum(!is.na(lyng_off_cur))
numbers$aoa_threshold <- ep$aoa_threshold
numbers$skill_min_pos <- ep$min_pos
numbers$skill_min_neg <- ep$min_neg
numbers$skill_thin_min <- ep$thin_min
numbers$skill_bio10_bin <- ep$bio10_bin
# fig-skill is read by looking up a bog's bio10, so the mapped bogs' bio10 under each scenario is
# drawn as bands. Recall stops at the warmest raised bog: no raised bog is warmer, so recall
# cannot be tested there.
lyng_bio_fut <- lyng_off_fut + axis_ref
lyng_bio_cur <- lyng_off_cur + axis_ref
lyng_bio_mild <- lyng_off_mild + axis_ref
for (sc in c("cur", "mild", "fut")) {
  numbers[[paste0("lyngstad_bio10_", sc, "_median")]] <- median(
    get(paste0("lyng_bio_", sc)),
    na.rm = TRUE
  )
}
ac <- ep$axis_comparison
# The deviance explained by each axis, false positives only (S3 Fig), and whether bio10 has the
# lowest AIC (0 if so) for the two forest sets where _setup.R guards that it does.
for (r in which(ac$metric == "fpr")) {
  numbers[[sprintf("axis_%s_fpr_%s_dev", ac$forests[r], ac$axis[r])]] <- ac$dev_expl[r]
}
for (r in which(ac$metric == "fpr" & ac$axis == "bio10" & ac$forests != "all")) {
  numbers[[sprintf("axis_%s_fpr_bio10_daic", ac$forests[r])]] <- ac$delta_aic[r]
}
bins_main <- ep$bio10_bins |> filter(forests == "main") |> arrange(abin)
pts_main <- ep$bio10_by_forest |> filter(forests == "main")
# Where the mapped bogs sit relative to the false-positive peak (17.50-18.25 C) under SSP3-7.0.
v <- lyng_bio_fut[!is.na(lyng_bio_fut)]
numbers$lyngstad_share_in_fpr_peak_fut <- mean(v >= 17.5 & v < 18.25)
numbers$lyngstad_share_beyond_fpr_peak_fut <- mean(v >= 18.25)
# Beyond 20 C the forests disagree: the one trained below 15.95 C still calls most absences
# raised bog, so the mean there is one forest's.
warm_fpr <- pts_main |>
  filter(bin_lo >= 20, !is.na(fpr_bog)) |>
  group_by(model) |>
  summarise(fpr = weighted.mean(fpr_bog, n_neg), .groups = "drop") |>
  arrange(desc(fpr))
numbers$fpr_above20_highest_forest <- warm_fpr$fpr[1]
numbers$fpr_above20_second_forest <- warm_fpr$fpr[2]

# The production RF on its own training cells, by the trees that had not used the cell
# (note to S5 Table): how often it calls an absence raised bog where the warm-truncation RFs
# do so liberally (17.50-18.25 C), and beyond. Read from the saved model, nothing is fitted.
prod_rf <- readRDS("output/pl2/model_production_brf.rds")
prod_oob <- tibble(
  bio10 = prod_rf$xvar$bio10,
  absence = prod_rf$yvar != "bog",
  bog_called = colnames(prod_rf$predicted.oob)[
    max.col(prod_rf$predicted.oob, ties.method = "first")
  ] == "bog"
) |>
  filter(absence, bio10 >= 17.5) |>
  mutate(range = ifelse(bio10 < 18.25, "peak", "beyond"))
stopifnot(!anyNA(prod_oob$bog_called), "bog" %in% colnames(prod_rf$predicted.oob))
for (r in c("peak", "beyond")) {
  numbers[[paste0("prod_oob_fpr_", r)]] <- mean(prod_oob$bog_called[prod_oob$range == r])
  numbers[[paste0("prod_oob_n_", r)]] <- sum(prod_oob$range == r)
}
rm(prod_rf)

SCEN_COL_ALL <- c(today = "#7a9cc6", SCEN_COL[c("SSP1-2.6", "SSP3-7.0")])
bands <- tibble(
  scen = c("today", "SSP1-2.6", "SSP3-7.0"),
  lo = c(quantile(lyng_bio_cur, 0.1, na.rm = TRUE), quantile(lyng_bio_mild, 0.1, na.rm = TRUE), quantile(lyng_bio_fut, 0.1, na.rm = TRUE)),
  hi = c(quantile(lyng_bio_cur, 0.9, na.rm = TRUE), quantile(lyng_bio_mild, 0.9, na.rm = TRUE), quantile(lyng_bio_fut, 0.9, na.rm = TRUE))
)
x_rng <- c(min(bins_main$bin_lo), max(bins_main$bin_hi))

bio10_panel <- function(metric, tag, ylab) {
  thin_applies <- metric == "recall_bog"
  # Opaque points, all alike: with transparency, forests that share a value look like one
  # darker point. Thin bins are marked by the line only.
  pts <- pts_main |> filter(!is.na(.data[[metric]]))
  # The mean as segments between neighbouring bins, dashed where either end is thin.
  ln <- bins_main |>
    filter(!is.na(.data[[metric]])) |>
    transmute(
      x = bio10, y = .data[[metric]], xend = lead(x), yend = lead(y),
      thin = thin_applies & (bin_thin | lead(bin_thin))
    ) |>
    filter(!is.na(xend))
  g <- ggplot() +
    geom_rect(data = bands, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf, fill = scen), alpha = 0.22) +
    scale_fill_manual(values = SCEN_COL_ALL, breaks = bands$scen, name = "mapped raised bogs (10-90%)")
  if (metric == "recall_bog") {
    g <- g +
      annotate("rect", xmin = axis_ref, xmax = Inf, ymin = -Inf, ymax = Inf, fill = "grey85") +
      annotate("text", x = (axis_ref + x_rng[2]) / 2, y = 0.97, size = 2.2, colour = "grey30", vjust = 1,
               lineheight = 0.9, label = "no raised bog is\nwarmer: recall\ncannot be tested")
  }
  g +
    geom_vline(xintercept = axis_ref, colour = "grey30") +
    geom_point(data = pts, aes(bio10_median, .data[[metric]]), size = 1.2, colour = "grey35") +
    geom_segment(data = ln, aes(x, y, xend = xend, yend = yend, linetype = thin), linewidth = 0.7) +
    scale_linetype_manual(values = c(`FALSE` = 1, `TRUE` = 2), guide = "none") +
    coord_cartesian(xlim = x_rng, ylim = c(0, 1)) +
    labs(title = tag, x = "bio10 of the cell (°C)", y = ylab) +
    theme_ms +
    theme(legend.position = "bottom")
}
p4a <- bio10_panel("fpr_bog", "A", "false-positive rate")
p4b <- bio10_panel("recall_bog", "B", "recall")
save_fig(p4a + p4b + plot_layout(guides = "collect") & theme(legend.position = "bottom"),
         "fig_skill_bio10", 7.5, 4.2)

# S3 Fig: which axis do the forests' false-positive rates line up on? Per-forest 0.25 C
# (bio10, offset) or 0.1 (DI) bins, the forests of fig-skill; deviance explained by the
# single-axis GAM (with forest random effect) in each panel. FPR only: recall cannot
# tell the axes apart, its rows sit in two clusters.
axis_lab <- c(bio10 = "absolute bio10 (°C)", offset = "offset beyond the RF's\nwarmest training raised bog (°C)",
              DI = "DI to the RF's training data")
ab <- ep$axis_bins |> mutate(axis = factor(axis_lab[axis], levels = axis_lab))
dev_txt <- ac |>
  filter(forests == "main", metric == "fpr") |>
  mutate(axis = factor(axis_lab[axis], levels = axis_lab),
         label = sprintf("deviance explained %.2f", dev_expl))
p_axes <- ggplot(ab, aes(value, fpr_bog, group = model, colour = ref_edge)) +
  geom_line(alpha = 0.8) +
  geom_point(size = 0.8) +
  geom_text(data = dev_txt, aes(x = -Inf, y = Inf, label = label), inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.3, size = 2.3) +
  facet_wrap(~axis, scales = "free_x", strip.position = "bottom") +
  scale_colour_viridis_c(name = "RF's warmest\ntraining raised bog (°C)") +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = NULL, y = "false-positive rate") +
  theme_ms +
  theme(strip.placement = "outside", legend.position = "right")
save_fig(p_axes, "fig_skill_axes", 7.5, 2.9)

# S5 Table: fig-skill's bins in numbers, then the cumulative arm on the same bins. Per
# bin, the forests that entered (recall: >= thin_min raised-bog rows; FPR: >= min_neg
# others; AUC: both), the held-out raised bogs and absences behind them (the most any one
# forest holds: the forests score largely the same rows), and each metric as the mean over
# forests with the range between them. `thin`: no forest holds min_pos raised bogs.
fmt_range <- function(est, lo, hi, n) {
  case_when(
    is.na(est) | n == 0 ~ "-",
    n == 1 ~ sprintf("%.2f", est),
    TRUE ~ sprintf("%.2f (%.2f-%.2f)", est, lo, hi)
  )
}
tbl_bio10 <- ep$bio10_bins |>
  arrange(factor(forests, levels = c("main", "cumulative")), abin) |>
  mutate(
    recall_bog = fmt_range(recall_bog, recall_bog_min, recall_bog_max, n_models_pos),
    fpr_bog = fmt_range(fpr_bog, fpr_bog_min, fpr_bog_max, n_models_neg),
    auc_bog = fmt_range(auc_bog, auc_bog_min, auc_bog_max, n_models),
    bio10_range = sprintf("%.2f to %.2f", bin_lo, bin_hi)
  ) |>
  select(
    forests,
    bio10_range,
    n_forests_recall = n_models_pos,
    n_forests_fpr = n_models_neg,
    n_bog = n_pos_max,
    n_absence = n_neg_max,
    thin = bin_thin,
    recall_bog,
    fpr_bog,
    auc_bog
  )
save_tbl(tbl_bio10, "tbl_bio10_bins")

## fig-projection: projected class probabilities over Norway ####

# Panels A-B: scores averaged over 2 km display blocks. Panels C-D: the class is decided
# per 250 m cell first, and a block is shown raised bog if any of its cells is predicted
# raised bog (otherwise its most probable class from the averaged scores). Taking the
# most probable class of the averaged scores alone hides the scattered future raised-bog
# cells: they are a median 3 of 64 cells in the blocks that hold any.
pred250_fig <- rast("output/pl2/rf_local_pred_brf.tif")
pred <- aggregate(pred250_fig, fact = AGG, fun = "mean", na.rm = TRUE)
any_bog <- c(
  aggregate(
    app(
      pred250_fig[[c("current_nonpeat", "current_otherpeat", "current_bog")]],
      which.max
    ) ==
      3,
    fact = AGG,
    fun = "max",
    na.rm = TRUE
  ),
  aggregate(
    app(
      pred250_fig[[c("future_nonpeat", "future_otherpeat", "future_bog")]],
      which.max
    ) ==
      3,
    fact = AGG,
    fun = "max",
    na.rm = TRUE
  )
)
names(any_bog) <- c("current_anybog", "future_anybog")
pred_df <- as.data.frame(c(pred, any_bog), xy = TRUE) |>
  mutate(
    current_class = c("nonpeat", "otherpeat", "bog")[
      max.col(
        cbind(current_nonpeat, current_otherpeat, current_bog),
        ties.method = "first"
      )
    ],
    future_class = c("nonpeat", "otherpeat", "bog")[
      max.col(
        cbind(future_nonpeat, future_otherpeat, future_bog),
        ties.method = "first"
      )
    ],
    current_class = ifelse(current_anybog == 1, "bog", current_class),
    future_class = ifelse(future_anybog == 1, "bog", future_class),
    current_class = factor(CLASS_LAB[current_class], levels = CLASS_LAB),
    future_class = factor(CLASS_LAB[future_class], levels = CLASS_LAB)
  )

prob_map <- function(col, title) {
  ggplot() +
    geom_raster(data = pred_df, aes(x, y, fill = .data[[col]])) +
    scale_fill_viridis_c(limits = c(0, 1), name = "raised-bog\nscore") +
    geom_sf(data = footprint, fill = NA, colour = "white", linewidth = 0.2) +
    coord_sf(expand = FALSE) +
    labs(title = title) +
    theme_map
}
class_map <- function(col, title) {
  ggplot() +
    geom_raster(data = pred_df, aes(x, y, fill = .data[[col]])) +
    scale_fill_manual(
      values = CLASS_COL,
      name = "predicted class",
      drop = FALSE
    ) +
    geom_sf(data = footprint, fill = NA, colour = "black", linewidth = 0.2) +
    coord_sf(expand = FALSE) +
    labs(title = title) +
    theme_map
}

p4 <- (prob_map("current_bog", "A  1981-2010") |
  prob_map("future_bog", "B  2071-2100")) /
  (class_map("current_class", "C  1981-2010") |
    class_map("future_class", "D  2071-2100")) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")
save_fig(p4, "fig_projection", 7.5, 8.2)

# Share of the projection domain in each class, current and future, for the text. Computed
# at the native 250 m grid, not on the 2 km display aggregate.
pred250 <- rast("output/pl2/rf_local_pred_brf.tif")
class_share <- bind_rows(lapply(c("current", "future"), function(scn) {
  lyr <- paste0(scn, "_", c("nonpeat", "otherpeat", "bog"))
  maj <- app(pred250[[lyr]], which.max)
  n <- freq(maj)
  tibble(
    scenario = scn,
    class = c("nonpeat", "otherpeat", "bog"),
    mean_probability = unname(unlist(global(
      pred250[[lyr]],
      "mean",
      na.rm = TRUE
    ))),
    majority_share = n$count[match(1:3, n$value)] / sum(n$count)
  )
})) |>
  mutate(across(where(is.numeric), ~ round(.x, 4)))
save_tbl(class_share, "tbl_domain_class_share")

# Predicted class today against 2071-2100 (SSP3-7.0) per 250 m cell of the domain: the
# cells predicted raised bog in the future but not today are the "newly suitable" ones.
cls <- c("nonpeat", "otherpeat", "bog")
cls_now <- app(pred250[[paste0("current_", cls)]], which.max)
cls_fut <- app(pred250[[paste0("future_", cls)]], which.max)
domain_transitions <- as.data.frame(
  crosstab(c(cls_now, cls_fut)),
  responseName = "n_cells"
) |>
  setNames(c("class_current", "class_future", "n_cells")) |>
  mutate(
    class_current = cls[as.integer(as.character(class_current))],
    class_future = cls[as.integer(as.character(class_future))],
    km2 = n_cells * 0.0625
  )
save_tbl(domain_transitions, "tbl_domain_transitions")

## S1 Fig and tbl-transitions (SSP3-7.0): change at the mapped raised bogs ####

lyng_pred <- st_read(
  "output/pl2/lyngstad_predictions.gpkg",
  layer = "brf",
  quiet = TRUE
)
lyng_pts <- lyng_pred |>
  mutate(geom = st_centroid(st_geometry(lyng_pred))) |>
  st_set_geometry("geom")

# One polygon has no cell that passes the land-use screen, so it has no prediction to plot.
p5a <- lyng_pred |>
  filter(!is.na(prob_bog_current), !is.na(prob_bog_future)) |>
  ggplot(aes(prob_bog_current, prob_bog_future)) +
  geom_abline(slope = 1, intercept = 0, linetype = 3, colour = "grey40") +
  geom_point(size = 0.9, alpha = 0.6, colour = "#2b6a3f") +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(
    title = "A",
    x = "P(raised bog), 1981-2010",
    y = "P(raised bog), 2071-2100"
  ) +
  theme_ms

norway_crop <- norway |>
  st_set_agr("constant") |>
  st_crop(st_bbox(no_grid))
p5b <- ggplot() +
  geom_sf(
    data = norway_crop,
    fill = "grey95",
    colour = "grey60",
    linewidth = 0.2
  ) +
  geom_sf(data = footprint, fill = NA, colour = "grey30", linewidth = 0.2) +
  geom_sf(data = lyng_pts, aes(colour = prob_bog_future), size = 0.8) +
  scale_colour_viridis_c(limits = c(0, 1), name = "P(raised bog)\n2071-2100") +
  coord_sf(
    xlim = c(
      st_bbox(footprint)["xmin"] - 50000,
      st_bbox(footprint)["xmax"] + 50000
    ),
    ylim = c(
      st_bbox(footprint)["ymin"] - 50000,
      st_bbox(footprint)["ymax"] + 50000
    ),
    expand = FALSE
  ) +
  labs(title = "B") +
  theme_map
save_fig(
  p5a + p5b + plot_layout(widths = c(1, 1.1)),
  "fig_lyngstad_change",
  7.5,
  4.2
)

tbl_trans <- lyng_pred |>
  st_drop_geometry() |>
  filter(!is.na(transition)) |>
  count(class_current, class_future, name = "n_polygons") |>
  mutate(
    class_current = CLASS_LAB[class_current],
    class_future = CLASS_LAB[class_future],
    share_pct = round(100 * n_polygons / sum(n_polygons), 1)
  ) |>
  arrange(desc(n_polygons))
save_tbl(tbl_trans, "tbl_transitions")

pb <- lyng_pred |> st_drop_geometry()
numbers$lyngstad_pbog_change_median <- median(pb$change_bog, na.rm = TRUE)
numbers$lyngstad_share_declining <- mean(pb$change_bog < 0, na.rm = TRUE)

## fig-reliability: reliability layers over the future domain ####

# No skill is mapped: A, how far each cell is beyond the warmest
# training raised bog; B, the dissimilarity index the area of applicability is cut on.
rel_agg <- aggregate(rel_fut[[c("offset", "DI")]], fact = AGG, fun = "mean", na.rm = TRUE)
rel_df <- as.data.frame(rel_agg, xy = TRUE)

p6a <- ggplot() +
  geom_raster(data = rel_df, aes(x, y, fill = offset)) +
  scale_fill_gradient2(
    low = "#2166ac",
    mid = "grey95",
    high = "#b2182b",
    midpoint = 0,
    name = "bio10 offset beyond\nthe warmest training\nraised bog (°C)"
  ) +
  geom_sf(data = footprint, fill = NA, colour = "black", linewidth = 0.2) +
  coord_sf(expand = FALSE) +
  labs(title = "A") +
  theme_map
p6b <- ggplot() +
  geom_raster(data = rel_df, aes(x, y, fill = DI)) +
  scale_fill_viridis_c(
    limits = c(0, ep$aoa_threshold),
    name = "dissimilarity\nindex (scale ends\nat the threshold)",
    na.value = "red"
  ) +
  geom_sf(data = footprint, fill = NA, colour = "white", linewidth = 0.2) +
  coord_sf(expand = FALSE) +
  labs(title = "B") +
  theme_map
save_fig(p6a + p6b, "fig_reliability", 7.5, 3.6)

## fig-scenarios and tbl-transitions: the milder scenario ####

# Polygon-level comparison written by pl2_compareScenarios.R (ID = row of the Lyngstad
# layer). The SSP3-7.0 classes must be the ones pl2_interpret.R wrote, or the two legs
# are not comparable.
poly_sc <- read_csv(
  "output/pl2/scenario_comparison_polygons.csv",
  show_col_types = FALSE
)
stopifnot(
  nrow(lyng_pred) == nrow(bogs),
  identical(lyng_pred$class_future[poly_sc$ID], poly_sc$class_harsh),
  identical(lyng_pred$class_current[poly_sc$ID], poly_sc$class_current)
)
today_bog <- poly_sc |> filter(class_current == "bog")

# A: what the polygons predicted raised bog today become, per scenario.
outcome <- bind_rows(
  today_bog |> count(outcome = class_mild) |> mutate(scenario = "SSP1-2.6"),
  today_bog |> count(outcome = class_harsh) |> mutate(scenario = "SSP3-7.0")
) |>
  group_by(scenario) |>
  mutate(share = n / sum(n)) |>
  ungroup() |>
  mutate(
    outcome = factor(
      CLASS_LAB[outcome],
      levels = CLASS_LAB[c("bog", "otherpeat", "nonpeat")]
    ),
    scenario = factor(scenario, levels = c("SSP3-7.0", "SSP1-2.6"))
  )
p7a <- ggplot(outcome, aes(share, scenario, fill = outcome)) +
  geom_col(width = 0.6, position = position_stack(reverse = TRUE)) +
  geom_text(
    data = filter(outcome, share >= 0.04),
    aes(label = n),
    position = position_stack(vjust = 0.5, reverse = TRUE),
    size = 2.6,
    colour = "white"
  ) +
  scale_fill_manual(
    values = CLASS_COL,
    name = "predicted class\nin 2071-2100"
  ) +
  scale_x_continuous(labels = scales::percent, expand = c(0, 0)) +
  labs(
    title = "A",
    x = sprintf(
      "share of the %d polygons predicted raised bog today",
      nrow(today_bog)
    ),
    y = NULL
  ) +
  theme_ms +
  theme(
    axis.text.y = element_text(
      colour = SCEN_COL[c("SSP3-7.0", "SSP1-2.6")],
      face = "bold"
    ),
    legend.position = "bottom"
  ) +
  guides(fill = guide_legend(nrow = 3))

# B: where the polygons that keep the class are.
persist_lab <- c(
  both = "raised bog under both scenarios",
  mild = "raised bog under SSP1-2.6 only",
  harsh = "raised bog under SSP3-7.0 only",
  none = "not raised bog under either"
)
map_sc <- lyng_pts |>
  mutate(ID = row_number()) |>
  inner_join(
    today_bog |>
      transmute(
        ID,
        persist = case_when(
          class_mild == "bog" & class_harsh == "bog" ~ "both",
          class_mild == "bog" ~ "mild",
          class_harsh == "bog" ~ "harsh",
          TRUE ~ "none"
        )
      ),
    by = "ID"
  ) |>
  mutate(persist = factor(persist_lab[persist], levels = persist_lab)) |>
  arrange(desc(persist)) # kept polygons are drawn last, on top
stopifnot(!anyNA(map_sc$persist))
p7b <- ggplot() +
  geom_sf(
    data = norway_crop,
    fill = "grey95",
    colour = "grey60",
    linewidth = 0.2
  ) +
  geom_sf(data = footprint, fill = NA, colour = "grey30", linewidth = 0.2) +
  geom_sf(data = map_sc, aes(colour = persist), size = 0.9, alpha = 0.8) +
  scale_colour_manual(
    values = c(
      "#2b6a3f",
      SCEN_COL[["SSP1-2.6"]],
      "#6a3d9a",
      SCEN_COL[["SSP3-7.0"]]
    ) |>
      setNames(persist_lab),
    name = "polygons predicted raised\nbog today",
    drop = TRUE
  ) +
  coord_sf(
    xlim = c(
      st_bbox(footprint)["xmin"] - 50000,
      st_bbox(footprint)["xmax"] + 50000
    ),
    ylim = c(
      st_bbox(footprint)["ymin"] - 50000,
      st_bbox(footprint)["ymax"] + 50000
    ),
    expand = FALSE
  ) +
  labs(title = "B") +
  theme_map +
  theme(legend.position = "bottom") +
  guides(
    colour = guide_legend(nrow = 4, override.aes = list(size = 2, alpha = 1))
  )
save_fig(p7a + p7b + plot_layout(widths = c(1, 1.1)), "fig_scenarios", 7.5, 4.6)

# The transition table with the two scenarios side by side, one row per
# (class today, class under the scenario) that occurs under either.
sc_n <- function(col) {
  poly_sc |> count(class_current, class_future = .data[[col]], name = "n")
}
tbl_sc <- full_join(
  sc_n("class_mild"),
  sc_n("class_harsh"),
  by = c("class_current", "class_future"),
  suffix = c("_ssp126", "_ssp370")
) |>
  mutate(
    across(starts_with("n_"), ~ replace_na(.x, 0L)),
    share_ssp126 = round(100 * n_ssp126 / nrow(poly_sc), 1),
    share_ssp370 = round(100 * n_ssp370 / nrow(poly_sc), 1),
    class_current = factor(
      CLASS_LAB[class_current],
      levels = CLASS_LAB[c("bog", "otherpeat", "nonpeat")]
    ),
    class_future = CLASS_LAB[class_future]
  ) |>
  arrange(class_current, desc(n_ssp126 + n_ssp370)) |>
  mutate(class_current = as.character(class_current))
save_tbl(tbl_sc, "tbl_transitions_scenarios")

# What the polygons that keep the class have in common (a gradient, not a split: the ranges
# overlap), and how far the raised-bog score falls under each scenario.
kept_cmp <- today_bog |>
  mutate(kept = class_mild == "bog")
numbers$n_polygons_scenario <- nrow(poly_sc)
numbers$n_bog_today_polygons <- nrow(today_bog)
numbers$n_bog_kept_mild <- sum(today_bog$class_mild == "bog")
numbers$n_bog_kept_harsh <- sum(today_bog$class_harsh == "bog")
numbers$kept_bio10_current_median <- median(kept_cmp$bio10_current[
  kept_cmp$kept
])
# Compared with the polygons that become non-peat, the same two groups as the persistence
# exploration in pl2 (the few that become other peat are left out there too).
numbers$nonpeat_bio10_current_median <- median(kept_cmp$bio10_current[
  kept_cmp$class_mild == "nonpeat"
])
numbers$polygon_pbog_change_mean_mild <- mean(
  poly_sc$pbog_mild - poly_sc$pbog_current
)
numbers$polygon_pbog_change_mean_harsh <- mean(
  poly_sc$pbog_harsh - poly_sc$pbog_current
)
numbers$polygon_share_declining_mild <- mean(
  poly_sc$pbog_mild < poly_sc$pbog_current
)

# The strict loss criterion per polygon, over all mapped polygons in the projection domain
# (the population of every share in the text): a polygon stays suitable if the mean of its future raised-bog score over its cells reaches the reference
# cut (10th percentile of the OOB score at the mapped raised-bog cells), the cut that
# pl2_calibrationCheck.R applies per cell. Polygons are the ecological unit of the text.
ref_cut <- read_csv(
  "output/pl2/scenario_comparison_criteria.csv",
  show_col_types = FALSE
) |>
  filter(
    population == "argmax bog today (Norway)",
    scenario == "current",
    criterion == "balanced P(bog) >= reference P10"
  ) |>
  pull(threshold)
stopifnot(length(ref_cut) == 1)
numbers$n_bog_strict_mild <- sum(poly_sc$pbog_mild >= ref_cut)
numbers$n_bog_strict_harsh <- sum(poly_sc$pbog_harsh >= ref_cut)
numbers$polygon_pbog_max_mild <- max(poly_sc$pbog_mild)
numbers$polygon_pbog_max_harsh <- max(poly_sc$pbog_harsh)

## S10 Table: restoration and protection of the mapped raised bogs ####

# From R/pl2_restorationProtection.R: one row per mapped
# raised-bog polygon (ID = row of the Lyngstad layer) with its fate in the scenario figure,
# its protection and the restoration projects in and beside it, and a long summary with
# the register checks and the protection tests. Numbers for the text and S10 Table; no
# figure.
rp_bogs <- read_csv(
  "output/pl2/bog_restoration_protection.csv",
  show_col_types = FALSE
)
rp_sum <- read_csv(
  "output/pl2/restoration_protection_summary.csv",
  show_col_types = FALSE
)
rp <- function(quantity, group = "all") {
  v <- rp_sum$value[rp_sum$quantity == quantity & rp_sum$group == group]
  stopifnot(length(v) == 1)
  v
}
# GUARD: the fates must be those of the scenario figure, or the two cannot be read together.
rp_chk <- inner_join(rp_bogs, poly_sc, by = "ID", suffix = c("", "_sc"))
stopifnot(
  nrow(rp_bogs) == nrow(bogs),
  nrow(rp_chk) == nrow(poly_sc),
  identical(rp_chk$class_current, rp_chk$class_current_sc),
  identical(rp_chk$class_mild, rp_chk$class_mild_sc),
  identical(rp_chk$class_harsh, rp_chk$class_harsh_sc)
)

# The four fates of the scenario figure (B), plus the polygons not raised bog today. The
# one polygon with no cell in the projection domain has no fate and is left out, as in the
# scenario figure and its table.
rp_fate_lab <- c(
  "raised bog under both" = "Raised bog under both scenarios",
  "raised bog under SSP1-2.6 only" = "Raised bog under SSP1-2.6 only",
  "raised bog under SSP3-7.0 only" = "Raised bog under SSP3-7.0 only",
  "lost under both" = "Raised bog under neither",
  "not raised bog today" = "Not raised bog today"
)
rp_cls <- rp_bogs |>
  filter(fate %in% names(rp_fate_lab)) |>
  mutate(
    restored_in = n_in_completed + n_in_planned > 0,
    restored_near = restored_in | n_beside_completed + n_beside_planned > 0,
    candidate_in = n_in_candidate > 0,
    candidate_near = candidate_in | n_beside_candidate > 0
  )
stopifnot(nrow(rp_cls) == nrow(poly_sc))
n_pct <- function(n, d) sprintf("%d (%.0f%%)", n, 100 * n / d)
rp_row <- function(d, label) {
  tibble(
    fate = label,
    polygons = nrow(d),
    protected = n_pct(sum(d$protected), nrow(d)),
    proposed = sum(d$proposed),
    value = sprintf("%.1f", mean(d$value_score)),
    restored_in = sum(d$restored_in),
    restored_near = sum(d$restored_near),
    candidate_in = sum(d$candidate_in),
    candidate_near = sum(d$candidate_near)
  )
}
tbl_rp <- bind_rows(
  lapply(names(rp_fate_lab), function(f) {
    rp_row(filter(rp_cls, fate == f), rp_fate_lab[[f]])
  }),
  rp_row(rp_cls, "All")
)
save_tbl(tbl_rp, "tbl_restoration_protection")

rp_persist <- rp_cls |> filter(fate_group == "persists under SSP1-2.6")
rp_lost <- rp_cls |> filter(fate_group == "lost under both")
rp_restored <- rp_cls |> filter(restored_in)

# Restoration register: raised bogs with completed or planned work in them, by fate
numbers$rp_n_restored <- nrow(rp_restored)
numbers$rp_n_restored_kept_mild <- sum(rp_restored$fate_group == "persists under SSP1-2.6", na.rm = TRUE)
numbers$rp_n_restored_kept_harsh <- sum(rp_restored$class_harsh == "bog")
numbers$rp_n_restored_lost <- sum(rp_restored$fate == "lost under both")
numbers$rp_n_restored_not_today <- sum(rp_restored$fate == "not raised bog today")
# Candidate projects (not yet assessed) in or within 250 m of a raised bog
numbers$rp_n_candidate_projects_in <- rp("projects_in", "candidate")
numbers$rp_n_candidate_projects_beside <- rp("projects_beside", "candidate")
numbers$rp_n_candidate_projects_on_lost <- rp("candidate_projects_in_or_beside", "lost under both")
# Protection, persisting against lost
numbers$rp_n_persist <- nrow(rp_persist)
numbers$rp_n_persist_protected <- sum(rp_persist$protected)
numbers$rp_n_lost <- nrow(rp_lost)
numbers$rp_n_lost_protected <- sum(rp_lost$protected)
numbers$rp_fisher_or <- rp("fisher_or")
numbers$rp_fisher_or_lo <- rp("fisher_or_lo")
numbers$rp_fisher_or_hi <- rp("fisher_or_hi")
numbers$rp_fisher_p <- rp("fisher_p")
numbers$rp_mh_or <- rp("mh_or")
numbers$rp_mh_or_lo <- rp("mh_or_lo")
numbers$rp_mh_or_hi <- rp("mh_or_hi")
numbers$rp_mh_p <- rp("mh_p")
numbers$rp_mh_n_regions <- rp("mh_n_regions")
# Where the persisting bogs are unprotected: the survey regions with no protected raised
# bog at all (Namdalen and Fosen is the one the text names).
rp_nf <- rp_cls |> filter(region == "Namdalen, Fosen")
numbers$rp_n_namdalen <- nrow(rp_nf)
numbers$rp_n_namdalen_protected <- sum(rp_nf$protected)
numbers$rp_n_namdalen_persist <- sum(rp_nf$fate_group == "persists under SSP1-2.6", na.rm = TRUE)
numbers$rp_namdalen_dist_km_median <- median(rp_nf$dist_protected_m) / 1000
# The survey's conservation value of the raised-bog parts (1 = highest), persisting
# against lost
numbers$rp_value_mean_persist <- rp("value_mean", "persists under SSP1-2.6")
numbers$rp_value_mean_lost <- rp("value_mean", "lost under both")
numbers$rp_value_wilcox_p <- rp("value_wilcox_p")
numbers$rp_value_region_coef <- rp("value_region_coef")
numbers$rp_value_region_se <- rp("value_region_se")

## tbl-frame: training frame ####

frame <- read_csv(
  "output/pl2/modeling_frame_summary.csv",
  show_col_types = FALSE
) |>
  filter(scenario == "current") |>
  mutate(
    response = CLASS_LAB[response],
    dataset = c(NO = "Norway", EU = "Europe")[dataset]
  ) |>
  select(dataset, response, rows) |>
  pivot_wider(names_from = dataset, values_from = rows) |>
  mutate(total = Norway + Europe)
save_tbl(frame, "tbl_frame")

## Table: partitions ####

# The partition axis is pinned (PARTITION_AXIS in R/config.R), not the top-VI material
# predictor; it is read from the settings registry entry the partitioning run recorded
# (`axis_rule = "pinned: <axis>"`), so the table names the axis the partitions were
# actually cut on (spec diff M4).
axis_rule <- read_csv("output/pipeline_settings.csv", show_col_types = FALSE) |>
  filter(
    script == "R/pl2_partitionDataByTopFeature.R",
    setting == "axis_rule"
  ) |>
  pull(value)
stopifnot(length(axis_rule) == 1, grepl("^pinned: ", axis_rule))
PART_AXIS <- sub("^pinned: ", "", axis_rule)

part <- read_csv(
  "output/pl2/modeling_frame_regional_partitioned_topfeature.csv",
  col_select = c(
    "scenario",
    "partition",
    "envelope_side",
    "response",
    "dataset",
    "x",
    "y",
    "bio10",
    all_of(PART_AXIS)
  ),
  show_col_types = FALSE
) |>
  filter(scenario == "current")

tbl_part <- part |>
  group_by(partition) |>
  summarise(
    axis_feature = PART_AXIS,
    axis_min = round(min(.data[[PART_AXIS]]), 2),
    axis_max = round(max(.data[[PART_AXIS]]), 2),
    axis_bog_min = round(min(.data[[PART_AXIS]][response == "bog"]), 2),
    axis_bog_max = round(max(.data[[PART_AXIS]][response == "bog"]), 2),
    bio10_min = round(min(bio10), 2),
    bio10_max = round(max(bio10), 2),
    bog_bio10_min = round(min(bio10[response == "bog"]), 2),
    bog_bio10_max = round(max(bio10[response == "bog"]), 2),
    n_bog = sum(response == "bog"),
    n_otherpeat = sum(response == "otherpeat"),
    n_nonpeat = sum(response == "nonpeat"),
    n_norway = sum(dataset == "NO"),
    n_europe = sum(dataset == "EU"),
    .groups = "drop"
  )
save_tbl(tbl_part, "tbl_partitions")

## tbl-cv and S3 Table: cross-validated skill ####

met <- read_csv("output/pl2/metrics_cv_topfeature.csv", show_col_types = FALSE)

# Raised-bog AUC (raised bog against the other two classes) per fold and slice. The fold
# metrics from pl2_evaluate.R keep only the macro AUC, so it is computed here from the
# saved held-out predictions, within each fold (one forest), as the bin curves should be.
calculate_ovr_auc <- local({
  e <- new.env()
  sys.source("R/functions.R", envir = e)
  e$calculate_ovr_auc
})
cv_pred <- read_csv(
  "output/pl2/predictions_cv_topfeature.csv",
  col_select = c(
    "arm",
    "train_partition",
    "test_partition",
    "dataset",
    "envelope_side",
    "response",
    "prob_bog"
  ),
  col_types = cols(.default = col_guess(), train_partition = col_character()),
  show_col_types = FALSE
)
auc_bog_fold <- bind_rows(
  cv_pred |> mutate(slice = "all"),
  cv_pred |> mutate(slice = dataset),
  cv_pred |> mutate(slice = envelope_side)
) |>
  group_by(arm, train_partition, test_partition, slice) |>
  summarise(
    auc_bog = calculate_ovr_auc(prob_bog, response == "bog"),
    .groups = "drop"
  )
# The warmest partition, as a label: test_partition is text since the truncation arm
# labels its held-out sets "above-<t>", so max() on it would sort those last.
warmest_partition <- as.character(max(part$partition))
numbers$lopo_auc_bog_warmest <- auc_bog_fold$auc_bog[
  auc_bog_fold$arm == "lopo" &
    auc_bog_fold$test_partition == warmest_partition &
    auc_bog_fold$slice == "all"
]
# The folds holding out an interior partition: the only ones scored inside their own training
# range, hence the skill that applies to bogs that stay inside it (SSP1-2.6). Mean over the
# folds.
interior_partitions <- setdiff(unique(part$partition), range(part$partition))
lopo_interior <- met |>
  mutate(test_partition = as.character(test_partition)) |>
  filter(arm == "lopo", slice == "all", test_partition %in% interior_partitions) |>
  select(test_partition, recall_bog, fpr_bog) |>
  left_join(
    auc_bog_fold |> filter(arm == "lopo", slice == "all") |> select(test_partition, auc_bog),
    by = "test_partition"
  )
stopifnot(nrow(lopo_interior) == length(ep$inside_models))
for (m in c("recall_bog", "fpr_bog", "auc_bog")) {
  numbers[[paste0("lopo_interior_", m)]] <- mean(lopo_interior[[m]])
}
# The same two sets of folds as rows of S3 Table ("interior", "warmest").
fold_sets <- function(d) {
  a <- d |>
    mutate(test_partition = as.character(test_partition)) |>
    filter(arm == "lopo", slice == "all")
  bind_rows(
    d |> mutate(test_partition = as.character(test_partition)),
    a |> filter(test_partition %in% interior_partitions) |> mutate(slice = "interior"),
    a |> filter(test_partition == warmest_partition) |> mutate(slice = "warmest")
  )
}
auc_bog_cv <- fold_sets(auc_bog_fold) |>
  group_by(arm, slice) |>
  summarise(auc_bog = mean(auc_bog, na.rm = TRUE), .groups = "drop") |>
  mutate(auc_bog = ifelse(is.nan(auc_bog), NA_real_, auc_bog))

tbl_cv <- fold_sets(met) |>
  filter(slice %in% c("all", "interior", "warmest", "NO", "EU", "inside", "below", "above")) |>
  group_by(arm, slice) |>
  summarise(
    n_folds = n(),
    n_test_rows = sum(n),
    median_n_train = median(n_train),
    macro_auc = mean(macro_auc, na.rm = TRUE),
    macro_gmean = mean(Gmean_macro, na.rm = TRUE),
    recall_bog = mean(recall_bog, na.rm = TRUE),
    recall_otherpeat = mean(recall_otherpeat, na.rm = TRUE),
    recall_nonpeat = mean(recall_nonpeat, na.rm = TRUE),
    fpr_bog = mean(fpr_bog, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(auc_bog_cv, by = c("arm", "slice")) |>
  mutate(
    slice = factor(
      slice,
      levels = c("all", "interior", "warmest", "NO", "EU", "inside", "below", "above")
    ),
    arm = factor(arm, levels = c("lopo", "truncation", "cumulative", "pairwise"))
  ) |>
  arrange(arm, slice) |>
  mutate(across(c(macro_auc:auc_bog), ~ round(.x, 3)))
save_tbl(tbl_cv, "tbl_cv")

## S1 Table: predictors ####

pred_desc <- c(
  bio01 = "Annual mean temperature",
  bio02 = "Mean diurnal temperature range",
  bio03 = "Isothermality",
  bio04 = "Temperature seasonality",
  bio05 = "Maximum temperature of the warmest month",
  bio06 = "Minimum temperature of the coldest month",
  bio07 = "Annual temperature range",
  bio08 = "Mean temperature of the wettest quarter",
  bio09 = "Mean temperature of the driest quarter",
  bio10 = "Mean temperature of the warmest quarter",
  bio11 = "Mean temperature of the coldest quarter",
  bio12 = "Annual precipitation",
  bio13 = "Precipitation of the wettest month",
  bio14 = "Precipitation of the driest month",
  bio15 = "Precipitation seasonality",
  bio16 = "Precipitation of the wettest quarter",
  bio17 = "Precipitation of the driest quarter",
  bio18 = "Precipitation of the warmest quarter",
  bio19 = "Precipitation of the coldest quarter",
  fcf = "Frost change frequency",
  gdd0 = "Growing degree days above 0 °C",
  gdd5 = "Growing degree days above 5 °C",
  gdd10 = "Growing degree days above 10 °C",
  gsl = "Growing season length",
  gsp = "Growing season precipitation",
  gst = "Growing season mean temperature",
  ngd0 = "Days with mean temperature above 0 °C",
  ngd5 = "Days with mean temperature above 5 °C",
  ngd10 = "Days with mean temperature above 10 °C",
  npp = "Potential net primary productivity",
  scd = "Snow cover days",
  swe = "Snow water equivalent",
  elevation = "Elevation",
  slope = "Slope",
  # Definitions as in R/pl0_prepareCHELSATrace.R (spec diff P1). The ice-free window is
  # the centennial TraCE slices no older than the cell's deglaciation (at most 16 ka).
  paleo_years_icefreeland = "Years since deglaciation (22,000 outside the ice sheets; NA under present-day ice)",
  paleo_bio01_mean_icefree = "Mean of annual mean temperature (°C) over the centennial slices since deglaciation, one every 500 years",
  paleo_bio01_sum_icefree = "Sum of annual mean temperature (°C) over the centennial slices since deglaciation, one every 500 years",
  paleo_bio12_mean_icefree = "Mean of annual precipitation over the centennial slices since deglaciation, one every 500 years",
  paleo_bio12_sum_icefree = "Sum of annual precipitation over the centennial slices since deglaciation, one every 500 years",
  paleo_bio01_mean_16ka = "Mean of annual mean temperature (°C) over the centennial slices from 16 ka to present, one every 500 years",
  paleo_bio01_sum_16ka = "Sum of annual mean temperature (°C) over the centennial slices from 16 ka to present, one every 500 years",
  paleo_bio12_mean_16ka = "Mean of annual precipitation over the centennial slices from 16 ka to present, one every 500 years",
  paleo_bio12_sum_16ka = "Sum of annual precipitation over the centennial slices from 16 ka to present, one every 500 years"
)
pred_source <- function(f) {
  case_when(
    f == "paleo_years_icefreeland" ~
      "Stroeven et al. 2016 isochrones (Fennoscandia); Seguinot et al. 2018 simulation (Alps)",
    grepl("_icefree$", f) ~ "CHELSA-TraCE21k, windowed by the deglaciation age",
    grepl("^paleo_", f) ~ "CHELSA-TraCE21k, derived",
    f %in%
      c(
        "elevation",
        "slope"
      ) ~ "DTM50 (Norway); AWS terrain tiles via elevatr (Europe)",
    grepl("^bio", f) ~ "CHELSA V2.1 bioclim",
    TRUE ~ "CHELSA V2.1 bioclim+"
  )
}

w <- read_csv(
  "output/pl2/weights_feature_data_partitioning.csv",
  show_col_types = FALSE
) |>
  filter(method == "Balanced Random Forest")
vi <- read_csv("output/pl2/variable_importance_brf.csv", show_col_types = FALSE)

tbl_pred <- w |>
  left_join(vi, by = c("feature" = "variable")) |>
  transmute(
    predictor = feature,
    description = unname(pred_desc[feature]),
    source = pred_source(feature),
    changes_under_scenario = if_else(dynamic, "yes", "no"),
    in_distance_metric = if_else(dynamic, "yes", "no"),
    projected_shift_sd = round(shift_sd, 2),
    importance_all = round(all, 4),
    importance_bog = round(bog, 4)
  ) |>
  arrange(desc(importance_all))
save_tbl(tbl_pred, "tblS_predictors")

## S2 Fig: Natura 2000 sites reporting 7110 over the mire regions ####

# Why the presences are confined to region IV (Methods, Europe; JV, 2026-12-17): habitat
# 7110 is reported far outside the typical raised bog region, notably in the Atlantic bog
# region (V), so the code alone does not pick out typical raised bogs. Reads the raw
# Natura 2000 release and the mire-region shapefile directly (as fig-studyarea reads the country
# borders): no pipeline output holds the 7110 sites outside the domain. One point per site,
# coloured by its best 7110 record (data quality "good" or not); representativity is not
# shown. 7120 is left out.

natura_gpkg <- "data/Natura2000_end2021_rev1_gpkg/Natura2000_end2021_rev1.gpkg"
hab_7110 <- st_read(natura_gpkg, layer = "HABITATS", quiet = TRUE) |>
  filter(HABITATCODE == "7110") |>
  group_by(SITECODE) |>
  summarise(good = any(DATAQUALITY %in% "G"), .groups = "drop") |>
  mutate(quality = if_else(good, "good", "moderate, poor or not given"))
sites_7110 <- st_read(
  natura_gpkg,
  layer = "NaturaSite_polygon",
  quiet = TRUE
) |>
  semi_join(hab_7110, by = "SITECODE") |>
  st_transform(CRS) |>
  st_make_valid() |>
  st_set_agr("constant") |>
  st_point_on_surface() |>
  left_join(hab_7110, by = "SITECODE")
# GUARD: every site with a 7110 record has a polygon
stopifnot(nrow(sites_7110) == nrow(hab_7110))

REGION_LAB <- c(
  III = "III northern fen",
  IV = "IV typical raised bog",
  V = "V Atlantic bog"
)
mire_regions <- st_read(
  "data/Tanneberger/mire_region_general/mire_region_general.shp",
  quiet = TRUE
) |>
  st_transform(CRS) |>
  st_make_valid() |>
  group_by(region) |>
  summarise(.groups = "drop") |>
  mutate(
    shown = if_else(
      region %in% names(REGION_LAB),
      REGION_LAB[region],
      "other regions"
    ),
    shown = factor(shown, levels = c(REGION_LAB, "other regions"))
  )
region_labs <- mire_regions |>
  st_set_agr("constant") |>
  st_point_on_surface()

bb_7110 <- c(xmin = 2.6e6, xmax = 6.6e6, ymin = 1.4e6, ymax = 5.4e6)
p_7110 <- ggplot() +
  geom_sf(
    data = countries,
    fill = "grey97",
    colour = "grey80",
    linewidth = 0.15
  ) +
  geom_sf(
    data = mire_regions,
    aes(fill = shown),
    colour = "grey45",
    linewidth = 0.25,
    alpha = 0.45
  ) +
  geom_sf_text(
    data = region_labs,
    aes(label = region),
    size = 2.6,
    colour = "grey20"
  ) +
  geom_sf(data = sites_7110, aes(colour = quality), size = 0.45) +
  scale_fill_manual(
    values = c(
      "III northern fen" = "#9ecae1",
      "IV typical raised bog" = "#a1d99b",
      "V Atlantic bog" = "#fdd0a2",
      "other regions" = "grey88"
    ),
    name = "Mire region"
  ) +
  scale_colour_manual(
    values = c("good" = "#1b3a1f", "moderate, poor or not given" = "#c1462c"),
    name = "Data quality of the 7110 record"
  ) +
  coord_sf(
    xlim = bb_7110[c("xmin", "xmax")],
    ylim = bb_7110[c("ymin", "ymax")],
    crs = CRS
  ) +
  guides(
    fill = guide_legend(ncol = 1, order = 1),
    colour = guide_legend(ncol = 1, order = 2, override.aes = list(size = 2))
  ) +
  theme_map +
  theme(legend.position = "bottom", legend.box = "horizontal")
save_fig(p_7110, "figS_natura7110", 6.5, 7)

## Study numbers ####

numbers_tbl <- tibble(
  quantity = names(numbers),
  value = vapply(numbers, function(v) as.numeric(v)[1], numeric(1))
)
print(as.data.frame(numbers_tbl), row.names = FALSE)
save_tbl(numbers_tbl, "study_numbers")

cat("\nDone.\n")

# sessionInfo ####

sessioninfo::session_info()
