# Mire-restoration projects against the projected fate of raised bogs (exploratory) ####

# PURPOSE: Overlays the Statsforvalteren mire-restoration register (projects and the
# restoration actions mapped under them) on the Lyngstad raised-bog polygons and on the
# production projection under current climate, SSP1-2.6 and SSP3-7.0 (the polygon fates of
# the ms scenario figure, and the 250 m class at the restoration sites). Asks two things:
#   1. Which restoration projects are on raised bogs, and is a project that falls outside a
#      raised-bog polygon really outside, or only georeferenced outside (a project point
#      placed beside the bog, or on another part of the same mire complex)?
#   2. What does each scenario predict for the raised bogs being restored?
#
# Reads pipeline outputs only; writes output/explore_restoration/. Input register:
# data/Statsforvalteren/myrrestaurering_20261221.gpkg (R/archive/explore_restoration_collate.R).
#
# How the georeferencing question is answered. A project is one point, placed by whoever
# registered it, so it may sit on the access road, the mire's centre or a neighbouring
# part of the complex. The restoration actions (dams, blocked ditches, breach dams,
# peat-cutting sites, reprofiling) are mapped one by one, so they show where the work is.
# Project names are not unique and match the action layers' area names only in part, so
# each action is linked to its nearest project point within LINK_M instead. A project then
# counts as on a raised bog if its point or any linked action is inside a Lyngstad M_TYPE A
# polygon. Failing that, it counts as part of the same mire complex as a raised bog if its
# point or actions are within NEAR_M of one, or lie in a Lyngstad polygon of another mire
# type, or in a contiguous AR50 mire complex (artype 60, touching polygons dissolved) that
# also holds a raised-bog polygon. Inside the survey footprint the Lyngstad mapping is
# complete, so a project that meets none of these is genuinely off raised bog. Outside the
# footprint no raised bog was mapped, so only the 250 m projection can be read there.

library(sf)
library(terra)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(ggplot2)
library(patchwork)

GPKG <- "data/DMraisedbog.gpkg"
REG <- "data/Statsforvalteren/myrrestaurering_20261221.gpkg"
OUT <- "output/explore_restoration"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

LINK_M <- 3000 # an action belongs to its nearest project point within this distance
NEAR_M <- 250 # within this of a raised-bog polygon counts as the same bog / complex
CLASSES <- c("nonpeat", "otherpeat", "bog")

# Project status, grouped. "Skal befares" / "Uavklart" are candidates not yet assessed;
# "Befart, ikke egnet" / "Ikke gjennomført" were assessed and dropped.
status_group <- function(s) {
  case_when(
    s == "Ferdig" ~ "completed",
    s %in% c("Planlagt", "IgangsattProsjekt", "IProsess") ~ "planned or under way",
    s %in% c("SkalBefares", "Uavklart") | is.na(s) ~ "candidate",
    s %in% c("BefartIkkeEgnet", "IkkeGjennomført") ~ "rejected",
    TRUE ~ NA_character_
  )
}
STATUS_LEV <- c("completed", "planned or under way", "candidate", "rejected")

## Load ####

# Features with empty geometry (1 project, ~145 actions in the 2026-12-21 snapshot) cannot
# be placed and are dropped.
projects <- st_read(REG, "prosjekt", quiet = TRUE) |>
  filter(!st_is_empty(geom)) |>
  mutate(
    status_group = factor(status_group(status), levels = STATUS_LEV),
    restaurertareal = as.numeric(restaurertareal)
  )
stopifnot(!anyNA(projects$status_group))

# Restoration actions. Aborted or destroyed actions are dropped; mapped but not yet blocked
# ditches are kept, because they mark the site of a planned project.
actions <- bind_rows(
  st_read(REG, "demninger", quiet = TRUE) |>
    filter(!damstatus %in% c("Avbrutt", "Ødelagt")) |>
    transmute(type = "dam", status = damstatus, name = omr),
  st_read(REG, "grofter", quiet = TRUE) |>
    transmute(type = "ditch", status = status_groft, name = prosjekt),
  st_read(REG, "brytningsdeminger", quiet = TRUE) |>
    filter(!statusstreng %in% c("Avbrutt, ikke egnet", "Ødelagt")) |>
    transmute(type = "breach dam", status = statusstreng, name = områdenavn),
  st_read(REG, "torvuttak", quiet = TRUE) |>
    transmute(type = "peat cutting", status = status, name = områdenavn),
  st_read(REG, "reprofilering", quiet = TRUE) |>
    transmute(type = "reprofiling", status = status, name = prosjekt)
) |>
  st_zm() |>
  filter(!st_is_empty(geom)) |>
  mutate(aid = row_number())

footprint <- st_read(GPKG, "nib-lyngstad-footprint", quiet = TRUE) |> st_transform(25833)
# ID = row of lyngstad-MTYPE_A, the key of scenario_comparison_polygons.csv.
bogs <- st_read(GPKG, "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  mutate(ID = row_number())
lyng_all <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid()
lyng_other <- lyng_all |> filter(is.na(M_TYPE) | !grepl("A", M_TYPE))

# Fate of each raised-bog polygon in the scenario figure (polygon-mean probabilities,
# argmax; pl2_compareScenarios.R).
fate <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE) |>
  mutate(
    fate = case_when(
      class_current != "bog" ~ "not predicted raised bog today",
      class_mild == "bog" & class_harsh == "bog" ~ "raised bog under both",
      class_mild == "bog" ~ "raised bog under SSP1-2.6 only",
      class_harsh == "bog" ~ "raised bog under SSP3-7.0 only",
      TRUE ~ "lost under both"
    )
  )
FATE_LEV <- c(
  "raised bog under both", "raised bog under SSP1-2.6 only",
  "raised bog under SSP3-7.0 only", "lost under both",
  "not predicted raised bog today", "not classified"
)

## Link each action to a project ####

near_proj <- st_nearest_feature(actions, projects)
actions$pid <- near_proj
actions$link_m <- as.numeric(st_distance(actions, projects[near_proj, ], by_element = TRUE))
actions$pid[actions$link_m > LINK_M] <- NA
cat("Actions linked to a project within", LINK_M, "m:", sum(!is.na(actions$pid)),
    "of", nrow(actions), "\n")

# Name agreement as a check on the spatial link (names are free text: compare the first
# word, lower case).
first_word <- function(x) tolower(sub("[^[:alnum:]æøåÆØÅ].*$", "", trimws(x)))
name_check <- actions |>
  st_drop_geometry() |>
  filter(!is.na(pid), !is.na(name)) |>
  mutate(agree = first_word(name) == first_word(projects$prosjekt[pid])) |>
  summarise(n = n(), share_name_agrees = mean(agree, na.rm = TRUE), .by = type)
print(name_check)

## Where each project point and action lies ####

# AR50 mire complexes: artype 60 polygons, joined into one complex wherever they touch
# (connected components of the touch graph; dissolving the geometry is far slower). Cached,
# since reading AR50 alone takes minutes.
cache <- file.path(OUT, "ar50_mire_complexes.rds")
if (file.exists(cache)) {
  complexes <- readRDS(cache)
} else {
  complexes <- st_read(
    "data/0000_25833_ar50_gdb.gdb",
    query = "SELECT artype FROM ar50 WHERE artype = 60",
    quiet = TRUE
  ) |>
    st_make_valid()
  comp <- igraph::graph_from_adj_list(st_touches(complexes), mode = "all") |>
    igraph::components()
  complexes$cid <- comp$membership
  saveRDS(complexes, cache)
}
bog_cids <- unique(complexes$cid[unlist(st_intersects(bogs, complexes))])
complexes$has_bog <- complexes$cid %in% bog_cids
cat("AR50 mire polygons:", nrow(complexes), "| complexes:", n_distinct(complexes$cid),
    "| complexes holding a raised bog:", length(bog_cids), "\n")

locate <- function(x) {
  in_bog <- st_intersects(x, bogs)
  nb <- st_nearest_feature(x, bogs)
  cx <- st_intersects(x, complexes)
  tibble(
    bog_ID = map_int(in_bog, ~ if (length(.x)) .x[1] else NA_integer_),
    near_bog_ID = nb,
    dist_bog_m = as.numeric(st_distance(x, bogs[nb, ], by_element = TRUE)),
    in_lyng_other = lengths(st_intersects(x, lyng_other)) > 0,
    in_bog_complex = map_lgl(cx, ~ any(complexes$has_bog[.x])),
    in_mire = lengths(cx) > 0,
    in_footprint = lengths(st_intersects(x, footprint)) > 0
  )
}
pt_loc <- locate(projects) |> rename_with(~ paste0("pt_", .x))
act_loc <- locate(actions)
actions <- bind_cols(actions, act_loc)

## Projection at project points and action sites ####

pred <- c(
  rast("output/pl2/rf_local_pred_brf.tif"),
  rast("output/pl2/rf_local_pred_brf_ssp126.tif")
)
SC <- c(current = "current_", ssp126 = "future_ssp126_", ssp370 = "future_")
prob_at <- function(x) {
  # Lines and polygons are read at a point on them (st_point_on_surface).
  # A few register features have empty geometry; they get NA.
  g <- st_geometry(x)
  ok <- !st_is_empty(g)
  out <- as.data.frame(matrix(NA_real_, length(g), nlyr(pred), dimnames = list(NULL, names(pred))))
  p <- st_point_on_surface(g[ok]) |> st_transform(3035)
  out[ok, ] <- terra::extract(pred, vect(p), ID = FALSE)
  out
}
argmax_cols <- function(df) {
  map_dfc(names(SC), function(s) {
    m <- as.matrix(df[paste0(SC[[s]], CLASSES)])
    cls <- rep(NA_character_, nrow(m))
    ok <- complete.cases(m)
    cls[ok] <- CLASSES[max.col(m[ok, , drop = FALSE], ties.method = "first")]
    tibble(!!paste0("cls_", s) := cls, !!paste0("pbog_", s) := df[[paste0(SC[[s]], "bog")]])
  })
}
act_prob <- prob_at(actions)
pt_prob <- prob_at(projects)

## Per-project summary ####

proj_act <- bind_cols(st_drop_geometry(actions), act_prob) |>
  filter(!is.na(pid)) |>
  group_by(pid) |>
  summarise(
    n_actions = n(),
    n_dams = sum(type == "dam"),
    act_n_in_bog = sum(!is.na(bog_ID)),
    act_share_in_bog = mean(!is.na(bog_ID)),
    # The raised bog most of the project's actions fall in (else the nearest one).
    act_bog_ID = if (any(!is.na(bog_ID))) {
      as.integer(names(which.max(table(bog_ID))))
    } else {
      as.integer(names(which.max(table(near_bog_ID))))
    },
    act_min_dist_bog_m = min(dist_bog_m),
    # How far the project point is from its own nearest mapped action: the size of the
    # georeferencing offset, where the actions show where the work is.
    pt_to_actions_m = min(link_m),
    act_any_lyng_other = any(in_lyng_other),
    act_any_bog_complex = any(in_bog_complex),
    act_share_in_mire = mean(in_mire),
    act_any_footprint = any(in_footprint),
    # Mean class probabilities over the action sites, then argmax (as for polygons).
    across(all_of(unname(unlist(map(SC, ~ paste0(.x, CLASSES))))), ~ mean(.x, na.rm = TRUE)),
    .groups = "drop"
  )
proj_act <- bind_cols(
  select(proj_act, !starts_with(c("current_", "future_"))),
  argmax_cols(proj_act) |> rename_with(~ paste0("site_", .x))
)

proj <- projects |>
  mutate(pid = row_number()) |>
  bind_cols(pt_loc, argmax_cols(pt_prob) |> rename_with(~ paste0("pt_", .x))) |>
  left_join(proj_act, by = "pid") |>
  mutate(
    n_actions = replace_na(n_actions, 0L),
    has_actions = n_actions > 0,
    # Distance from the work to the nearest raised bog: from the actions if mapped, else
    # from the point.
    work_dist_bog_m = coalesce(act_min_dist_bog_m, pt_dist_bog_m),
    in_footprint = pt_in_footprint | coalesce(act_any_footprint, FALSE),
    relation = case_when(
      !is.na(pt_bog_ID) ~ "point in raised bog",
      coalesce(act_n_in_bog, 0L) > 0 ~ "actions in raised bog, point outside",
      pmin(pt_dist_bog_m, coalesce(act_min_dist_bog_m, Inf)) <= NEAR_M ~
        "within 250 m of raised bog",
      pt_in_bog_complex | coalesce(act_any_bog_complex, FALSE) ~
        "same AR50 mire complex as a raised bog",
      in_footprint & (pt_in_lyng_other | coalesce(act_any_lyng_other, FALSE)) ~
        "surveyed, in another Lyngstad mire type",
      in_footprint ~ "surveyed, no raised bog within 250 m",
      TRUE ~ "outside survey footprint"
    ),
    # The raised-bog polygon the project is read against.
    bog_ID = case_when(
      !is.na(pt_bog_ID) ~ pt_bog_ID,
      coalesce(act_n_in_bog, 0L) > 0 ~ act_bog_ID,
      relation %in% c("within 250 m of raised bog", "same AR50 mire complex as a raised bog") ~
        if_else(
          coalesce(act_min_dist_bog_m, Inf) < pt_dist_bog_m, act_bog_ID, pt_near_bog_ID
        ),
      TRUE ~ NA_integer_
    )
  ) |>
  left_join(select(fate, ID, class_current, class_mild, class_harsh, fate), by = c("bog_ID" = "ID")) |>
  mutate(
    fate = case_when(
      is.na(bog_ID) ~ NA_character_,
      is.na(fate) ~ "not classified",
      TRUE ~ fate
    ),
    # The 250 m class where the work is: over the actions if there are any, else at the point.
    cls_current = coalesce(site_cls_current, pt_cls_current),
    cls_ssp126 = coalesce(site_cls_ssp126, pt_cls_ssp126),
    cls_ssp370 = coalesce(site_cls_ssp370, pt_cls_ssp370),
    pbog_current = coalesce(site_pbog_current, pt_pbog_current),
    pbog_ssp126 = coalesce(site_pbog_ssp126, pt_pbog_ssp126),
    pbog_ssp370 = coalesce(site_pbog_ssp370, pt_pbog_ssp370)
  )
REL_LEV <- c(
  "point in raised bog", "actions in raised bog, point outside",
  "within 250 m of raised bog", "same AR50 mire complex as a raised bog",
  "surveyed, in another Lyngstad mire type", "surveyed, no raised bog within 250 m",
  "outside survey footprint"
)
proj$relation <- factor(proj$relation, levels = REL_LEV)

st_write(proj, file.path(OUT, "restoration_projects_overlay.gpkg"), "projects",
         delete_dsn = TRUE, quiet = TRUE)
st_write(actions, file.path(OUT, "restoration_projects_overlay.gpkg"), "actions", quiet = TRUE)

## Tables ####

pd <- st_drop_geometry(proj)

tab_relation <- pd |>
  count(status_group, relation) |>
  pivot_wider(names_from = status_group, values_from = n, values_fill = 0) |>
  arrange(relation)
cat("\nProjects by relation to the mapped raised bogs and status:\n")
print(as.data.frame(tab_relation))
write_csv(tab_relation, file.path(OUT, "projects_by_relation.csv"), append = FALSE)

# Georeferencing: distance from each project point to its own nearest mapped action.
georef <- pd |>
  filter(has_actions) |>
  summarise(
    n = n(),
    share_within_50m = mean(pt_to_actions_m <= 50),
    share_within_250m = mean(pt_to_actions_m <= 250),
    q50 = median(pt_to_actions_m), q90 = quantile(pt_to_actions_m, 0.9),
    .by = status_group
  )
cat("\nDistance from project point to its nearest own action (m):\n")
print(as.data.frame(georef), digits = 3)
write_csv(georef, file.path(OUT, "georeferencing_offsets.csv"), append = FALSE)

# Inside the survey footprint: how far is the work from the nearest raised bog?
dist_bands <- pd |>
  filter(in_footprint) |>
  mutate(band = cut(work_dist_bog_m, c(-Inf, 0, 250, 1000, 5000, Inf),
                    labels = c("inside", "0-250 m", "250 m-1 km", "1-5 km", "> 5 km"))) |>
  count(status_group, band) |>
  pivot_wider(names_from = band, values_from = n, values_fill = 0)
cat("\nProjects inside the survey footprint, by distance from the work to a raised bog:\n")
print(as.data.frame(dist_bands))
write_csv(dist_bands, file.path(OUT, "projects_distance_bands.csv"), append = FALSE)

# Distance from project point to raised bog, for points outside but with actions inside:
# how far off the georeferencing is.
offset <- pd |>
  filter(relation == "actions in raised bog, point outside") |>
  summarise(n = n(), q25 = quantile(pt_dist_bog_m, 0.25), median = median(pt_dist_bog_m),
            q75 = quantile(pt_dist_bog_m, 0.75), max = max(pt_dist_bog_m))
cat("\nPoint-to-bog distance where the actions are in the bog but the point is not (m):\n")
print(as.data.frame(offset))

# Fate of the raised bogs that completed and planned projects restore, one row per bog
# polygon (several projects can share one bog).
on_bog <- c("point in raised bog", "actions in raised bog, point outside",
            "within 250 m of raised bog", "same AR50 mire complex as a raised bog")
tab_fate_proj <- pd |>
  filter(relation %in% on_bog) |>
  mutate(
    link = if_else(relation %in% on_bog[1:2], "in raised bog", "adjacent / same complex"),
    fate = factor(fate, levels = FATE_LEV)
  ) |>
  count(status_group, link, fate) |>
  pivot_wider(names_from = fate, values_from = n, values_fill = 0)
cat("\nProjects on or beside a mapped raised bog, by the bog's fate (scenario figure):\n")
print(as.data.frame(tab_fate_proj))
write_csv(tab_fate_proj, file.path(OUT, "projects_by_fate.csv"), append = FALSE)

bogs_restored <- pd |>
  filter(relation %in% on_bog[1:2], status_group %in% STATUS_LEV[1:2]) |>
  distinct(bog_ID, fate)
cat("\nDistinct raised-bog polygons with a completed or planned project in them:",
    nrow(bogs_restored), "of", nrow(bogs), "\n")
print(table(factor(bogs_restored$fate, levels = FATE_LEV)))

# The same at action level: every dam, ditch, etc. read against its bog's fate.
act_fate <- st_drop_geometry(actions) |>
  filter(!is.na(bog_ID)) |>
  left_join(select(fate, ID, fate), by = c("bog_ID" = "ID")) |>
  mutate(fate = factor(coalesce(fate, "not classified"), levels = FATE_LEV)) |>
  count(type, fate) |>
  pivot_wider(names_from = fate, values_from = n, values_fill = 0)
cat("\nRestoration actions inside raised-bog polygons, by the bog's fate:\n")
print(as.data.frame(act_fate))
cat("Share of all actions inside a raised-bog polygon:",
    round(mean(!is.na(actions$bog_ID)), 3), "| inside the footprint:",
    round(mean(actions$in_footprint), 3), "\n")
write_csv(act_fate, file.path(OUT, "actions_by_fate.csv"), append = FALSE)

# 250 m class at the restoration sites, every project (including those off the survey
# footprint), for completed and planned projects.
tab_cells <- pd |>
  filter(status_group %in% STATUS_LEV[1:2]) |>
  mutate(on_bog = if_else(relation %in% on_bog, "on or beside raised bog", "elsewhere")) |>
  count(on_bog, cls_current, cls_ssp126, cls_ssp370)
cat("\n250 m class at completed / planned restoration sites (current -> SSP1-2.6 / SSP3-7.0):\n")
print(as.data.frame(tab_cells))
write_csv(tab_cells, file.path(OUT, "projects_cell_classes.csv"), append = FALSE)

write_csv(
  pd |> select(
    pid, prosjekt, status, status_group, fylke, komm, oppstartår, ferdigår, restaurertareal,
    n_actions, n_dams, relation, bog_ID, pt_dist_bog_m, act_min_dist_bog_m,
    work_dist_bog_m, pt_to_actions_m,
    act_share_in_bog, fate, class_current, class_mild, class_harsh,
    cls_current, cls_ssp126, cls_ssp370, pbog_current, pbog_ssp126, pbog_ssp370
  ),
  file.path(OUT, "projects_overlay.csv"),
  append = FALSE
)

## Figures ####

FATE_COL <- c(
  "raised bog under both" = "#2b6a3f",
  "raised bog under SSP1-2.6 only" = "#e69f00",
  "raised bog under SSP3-7.0 only" = "#6a3d9a",
  "lost under both" = "#b2182b",
  "not predicted raised bog today" = "grey55",
  "not classified" = "grey80"
)
theme_map <- theme_void(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

# A: the scenario-figure map with the completed / planned projects on it.
bog_pts <- bogs |>
  st_point_on_surface() |>
  left_join(select(fate, ID, fate), by = "ID") |>
  mutate(fate = factor(coalesce(fate, "not classified"), levels = FATE_LEV))
active <- proj |> filter(status_group %in% STATUS_LEV[1:2])
bb <- st_bbox(st_buffer(footprint, 50000))
norway <- rnaturalearth::ne_countries(scale = 10, country = "Norway", returnclass = "sf") |>
  st_transform(25833) |>
  st_crop(bb)
pA <- ggplot() +
  geom_sf(data = norway, fill = "grey95", colour = "grey60", linewidth = 0.2) +
  geom_sf(data = footprint, fill = NA, colour = "grey30", linewidth = 0.2) +
  geom_sf(data = arrange(bog_pts, desc(fate)), aes(colour = fate), size = 0.7) +
  geom_sf(
    data = active,
    aes(shape = relation %in% on_bog),
    colour = "black", fill = NA, size = 1.4, stroke = 0.4
  ) +
  scale_colour_manual(values = FATE_COL, name = "Lyngstad raised bog", drop = FALSE) +
  scale_shape_manual(
    values = c(`TRUE` = 24, `FALSE` = 4),
    labels = c(`TRUE` = "on / beside raised bog", `FALSE` = "elsewhere"),
    name = "completed or planned\nrestoration project"
  ) +
  coord_sf(xlim = bb[c(1, 3)], ylim = bb[c(2, 4)], expand = FALSE) +
  labs(title = "A") +
  theme_map +
  theme(legend.position = "right", legend.box = "vertical") +
  guides(colour = guide_legend(ncol = 1, override.aes = list(size = 2)),
         shape = guide_legend(ncol = 1))

# B: relation to the raised bogs by status.
pB <- ggplot(pd, aes(y = forcats::fct_rev(status_group), fill = relation)) +
  geom_bar(position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c(
    "#1b7837", "#5aae61", "#a6dba0", "#d9f0d3", "#c2a5cf", "#9970ab", "grey75"
  ), name = NULL) +
  labs(title = "B", x = "restoration projects", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold")) +
  guides(fill = guide_legend(ncol = 1))
# C: distance from the work to the nearest raised bog, inside the survey footprint.
pC <- pd |>
  filter(in_footprint, status_group %in% STATUS_LEV[1:2]) |>
  ggplot(aes(pmax(work_dist_bog_m, 10))) +
  stat_ecdf(aes(colour = status_group), geom = "step") +
  geom_vline(xintercept = NEAR_M, linetype = 2, colour = "grey50") +
  scale_x_log10(labels = scales::label_number(big.mark = ","),
                breaks = c(10, 100, 250, 1000, 10000)) +
  scale_colour_manual(values = c("black", "grey55"), name = NULL) +
  labs(title = "C", x = "distance from the work to the nearest raised bog (m; 10 = inside)",
       y = "share of projects in the survey footprint") +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, "restoration_overlay_map.png"),
       pA + (pB / pC) + plot_layout(widths = c(1.4, 1)),
       width = 12, height = 8, dpi = 200, bg = "white")

# Zooms: the completed / planned projects whose point is outside a raised bog but which are
# tied to one, largest first, to check the georeferencing by eye.
zoom_ids <- pd |>
  filter(status_group %in% STATUS_LEV[1:2], relation %in% on_bog[2:4]) |>
  arrange(desc(n_actions)) |>
  slice_head(n = 12) |>
  pull(pid)
# And the nearest of those judged off raised bog (work 250 m-2 km from one).
zoom_ids_off <- pd |>
  filter(status_group %in% STATUS_LEV[1:2], in_footprint, !relation %in% on_bog,
         work_dist_bog_m <= 2000) |>
  arrange(work_dist_bog_m) |>
  slice_head(n = 12) |>
  pull(pid)
zoom_panel <- function(i) {
  p <- proj[proj$pid == i, ]
  a <- actions |> filter(pid == i)
  # Square window around the point, its actions and the nearest raised bog.
  nb <- bogs[p$pt_near_bog_ID, ]
  bb0 <- st_bbox(st_union(c(st_geometry(p), st_geometry(a), st_geometry(nb))))
  half <- max(bb0["xmax"] - bb0["xmin"], bb0["ymax"] - bb0["ymin"]) / 2 + 200
  cx <- mean(bb0[c("xmin", "xmax")]); cy <- mean(bb0[c("ymin", "ymax")])
  box <- st_bbox(c(xmin = cx - half, ymin = cy - half, xmax = cx + half, ymax = cy + half),
                 crs = st_crs(25833))
  clip <- function(x) {
    x <- x[lengths(st_intersects(x, st_as_sfc(box))) > 0, ]
    suppressWarnings(st_crop(x, box))
  }
  ggplot() +
    geom_sf(data = clip(complexes), fill = "#f2e8c9", colour = NA) +
    geom_sf(data = clip(lyng_other), fill = NA, colour = "grey40", linewidth = 0.3) +
    geom_sf(data = clip(bogs), fill = "#2b6a3f", alpha = 0.35, colour = "#2b6a3f") +
    geom_sf(data = filter(a, st_geometry_type(a) != "POINT"), colour = "#2166ac", linewidth = 0.3) +
    geom_sf(data = filter(a, st_geometry_type(a) == "POINT"), colour = "#2166ac", size = 0.4) +
    geom_sf(data = p, shape = 21, fill = "red", size = 2.5) +
    coord_sf(xlim = box[c(1, 3)], ylim = box[c(2, 4)], expand = FALSE, datum = NA) +
    labs(
      title = paste0(p$prosjekt, " (", p$status, ")"),
      subtitle = paste0(p$relation, "\n", p$n_actions, " actions; point ",
                        round(p$pt_dist_bog_m), " m, work ", round(p$work_dist_bog_m),
                        " m from raised bog\nbog fate: ", coalesce(p$fate, "-"),
                        "; 250 m class now/126/370: ",
                        p$cls_current, "/", p$cls_ssp126, "/", p$cls_ssp370)
    ) +
    theme_void(base_size = 7) +
    theme(plot.title = element_text(face = "bold", size = 7), plot.subtitle = element_text(size = 6),
          panel.border = element_rect(fill = NA, colour = "grey70"))
}
zoom_caption <- paste(
  "Green fill: Lyngstad raised bog (M_TYPE A); grey outline: other Lyngstad mire polygons;",
  "beige: AR50 mire; blue: dams and ditches linked to the project; red: project point."
)
for (z in list(list(zoom_ids, "restoration_overlay_zooms.png"),
               list(zoom_ids_off, "restoration_overlay_zooms_offbog.png"))) {
  ggsave(
    file.path(OUT, z[[2]]),
    wrap_plots(map(z[[1]], zoom_panel), ncol = 4) +
      plot_annotation(caption = zoom_caption),
    width = 13, height = 11.5, dpi = 200, bg = "white"
  )
}

# sessionInfo ####
sessionInfo()
