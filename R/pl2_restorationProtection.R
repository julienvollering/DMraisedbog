# Restoration and protection of the raised bogs, against their projected fate ####

# PURPOSE: Reads the mire-restoration register and the protected areas against the fate of each mapped raised bog in S1 Fig (C), and writes one per-bog table and one summary.
#
# REPORTED IN: Methods, "Restoration and protection of the mapped raised bogs"; Results, "Which
# raised bogs persist, and their protection"; S10 Table. Not reported: the logistic regression with bog size, the
# overlap and area shares, the counts by region and project status, and the name check. They
# stay in the long summary as checks on the reported contrasts. History:
# plan_restorationProtection.md.
#
# Two questions on the Lyngstad raised-bog polygons:
#  1. Restoration. Which raised bogs have mire-restoration projects in them (completed,
#     planned, candidate), and what does each scenario predict for them?
#  2. Protection. Are the raised bogs that persist under SSP1-2.6 less protected than those
#     lost under both scenarios?
# Raised bogs are a small part of the restoration programme (a few per cent of the mapped
# actions fall in one), so this describes where restoration and protection meet the
# raised bogs; it does not evaluate the programme.
#
# Fate. The polygon fate of S1 Fig (C): polygon-mean class probabilities, argmax,
# under current climate, SSP1-2.6 and SSP3-7.0 (pl2_compareScenarios.R). A polygon
# "persists under SSP1-2.6" if it is raised bog today and under SSP1-2.6 (whatever it is
# under SSP3-7.0), and is "lost under both" if it is raised bog today and under neither.
#
# Restoration. A project is one point, placed by whoever registered it; the restoration
# actions under it (dams, blocked ditches, breach dams, peat-cutting sites, reprofiling)
# are mapped one by one and show where the work is. Project names are free text and not
# unique, so each action is linked to its nearest project point within LINK_M, and the
# first-word agreement of the action's area name with the project's name is printed as a
# check on that link. A project is "in" a raised bog if its point or any of its actions is
# inside a Lyngstad M_TYPE A polygon, "beside" one if not in but within NEAR_M of one, and
# "elsewhere" otherwise. The Lyngstad polygons are accurate (aerial-photo mapping), so the
# headline counts "in" only; "beside" is reported alongside (JV). Inside
# the survey footprint the mapping is complete, so a project elsewhere is off raised bog;
# outside the footprint no raised bog was mapped.
#
# Protection. Miljødirektoratet's current protected areas, every verneform (JV: the
# register only, nothing outside it); proposed areas are kept apart. A polygon is
# protected if at least PROT_SHARE of its area lies inside a protected area (JV);
# the share itself is kept, so the threshold can be varied downstream. Persistence
# is a summer-warmth gradient (notebook 2026-11-19) and protection history differs by
# county, so the comparison is also made within Lyngstad survey regions; it remains
# descriptive.
#
# Conservation value. The Lyngstad survey rated each mire part (myrmassiv) on a five-point
# scale, 1 = highest value (TOT_VURD, "Verdivurdering" in the appendix tables of
# @lyngstadKartleggingAvTypisk2015). It is the only assessment in the geodata: the
# survey's påvirkning/tilstand (P/T) is given per locality in the reports only (notebook
# 2026-12-21 (f)). A raised-bog polygon of lyngstad-MTYPE_A is the union of the A parts it
# holds, so its value is the area-weighted mean over those parts.
#
# Reads the two register GeoPackages (pl0_collateRestorationProtection.R), the
# lyngstad-MTYPE_A and lyngstad-polygons layers, and scenario_comparison_polygons.csv.
# No rasters.

library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)

source("R/config.R")

GPKG <- "data/DMraisedbog.gpkg"
REG <- file.path(
  "data/Statsforvalteren",
  paste0("myrrestaurering_", RESTORATION_SNAPSHOT, ".gpkg")
)
VERN <- file.path(
  "data/Miljodirektoratet",
  paste0("naturvern_", RESTORATION_SNAPSHOT, ".gpkg")
)
OUT <- "output/pl2"

LINK_M <- 3000 # an action belongs to its nearest project point within this distance
NEAR_M <- 250 # a project not in a raised bog but within this of one is "beside" it
PROT_SHARE <- 0.5 # share of a bog's area inside protected areas for it to count protected

record_settings(
  "R/pl2_restorationProtection.R",
  RESTORATION_SNAPSHOT = RESTORATION_SNAPSHOT,
  LINK_M = LINK_M,
  NEAR_M = NEAR_M,
  PROT_SHARE = PROT_SHARE
)

# Project status, grouped. "Skal befares" and "Uavklart" are candidates not yet assessed;
# "Befart, ikke egnet" and "Ikke gjennomført" were assessed and dropped.
status_group <- function(s) {
  case_when(
    s == "Ferdig" ~ "completed",
    s %in% c("Planlagt", "IgangsattProsjekt", "IProsess") ~ "planned",
    s %in% c("SkalBefares", "Uavklart") | is.na(s) ~ "candidate",
    s %in% c("BefartIkkeEgnet", "IkkeGjennomført") ~ "rejected",
    TRUE ~ NA_character_
  )
}
STATUS_LEV <- c("completed", "planned", "candidate", "rejected")

FATE_LEV <- c(
  "raised bog under both",
  "raised bog under SSP1-2.6 only",
  "raised bog under SSP3-7.0 only",
  "lost under both",
  "not raised bog today",
  "not classified"
)

# Lyngstad survey region: the source file of the survey (fileindex, in the order
# pl0_collateLyngstad.R reads the raw shapefiles).
REGION <- c(
  "1" = "Hedmark",
  "2" = "Hedmark",
  "3" = "Akershus, Østfold, Vestfold",
  "4" = "Hedmark",
  "5" = "Hedmark",
  "6" = "Sørlandet",
  "7" = "Telemark, Buskerud",
  "8" = "Nordland",
  "9" = "Namdalen, Fosen"
)

## Raised bogs and their fate ####

# ID = row of lyngstad-MTYPE_A, the key of scenario_comparison_polygons.csv.
bogs <- st_read(GPKG, "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  mutate(ID = row_number(), area_ha = as.numeric(st_area(geom)) / 1e4)

lyng_all <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  select(fileindex)
bogs$region <- unname(REGION[st_join(bogs, lyng_all, largest = TRUE)$fileindex])
stopifnot(!anyNA(bogs$region))

poly <- read_csv(
  file.path(OUT, "scenario_comparison_polygons.csv"),
  show_col_types = FALSE
)
stopifnot(!anyDuplicated(poly$ID), all(poly$ID %in% bogs$ID))
bogs <- bogs |>
  left_join(
    select(poly, ID, class_current, class_mild, class_harsh, pbog_current, pbog_mild, pbog_harsh),
    by = "ID"
  ) |>
  mutate(
    fate = case_when(
      is.na(class_current) ~ "not classified",
      class_current != "bog" ~ "not raised bog today",
      class_mild == "bog" & class_harsh == "bog" ~ "raised bog under both",
      class_mild == "bog" ~ "raised bog under SSP1-2.6 only",
      class_harsh == "bog" ~ "raised bog under SSP3-7.0 only",
      TRUE ~ "lost under both"
    ),
    fate = factor(fate, levels = FATE_LEV),
    # The contrast of the protection question.
    fate_group = case_when(
      fate %in% FATE_LEV[1:2] ~ "persists under SSP1-2.6",
      fate == "lost under both" ~ "lost under both",
      TRUE ~ NA_character_
    )
  )
cat("Raised-bog polygons:", nrow(bogs), "| by fate:\n")
print(table(bogs$fate))

## Restoration register ####

projects <- st_read(REG, "prosjekt", quiet = TRUE) |>
  filter(!st_is_empty(geom)) |>
  mutate(
    pid = row_number(),
    status_group = factor(status_group(status), levels = STATUS_LEV)
  )
stopifnot(!anyNA(projects$status_group))

# Aborted or destroyed actions are dropped; mapped ditches not yet blocked are kept,
# because they mark the site of a planned project.
actions <- bind_rows(
  st_read(REG, "demninger", quiet = TRUE) |>
    filter(!damstatus %in% c("Avbrutt", "Ødelagt")) |>
    transmute(type = "dam", name = omr),
  st_read(REG, "grofter", quiet = TRUE) |>
    transmute(type = "ditch", name = prosjekt),
  st_read(REG, "brytningsdeminger", quiet = TRUE) |>
    filter(!statusstreng %in% c("Avbrutt, ikke egnet", "Ødelagt")) |>
    transmute(type = "breach dam", name = områdenavn),
  st_read(REG, "torvuttak", quiet = TRUE) |>
    transmute(type = "peat cutting", name = områdenavn),
  st_read(REG, "reprofilering", quiet = TRUE) |>
    transmute(type = "reprofiling", name = prosjekt)
) |>
  st_zm() |>
  filter(!st_is_empty(geom))
cat(
  "\nProjects:", nrow(projects), "| actions:", nrow(actions), "\n"
)
print(table(projects$status_group))

## 1. Link each action to its nearest project point ####

near_proj <- st_nearest_feature(actions, projects)
actions$link_m <- as.numeric(
  st_distance(actions, projects[near_proj, ], by_element = TRUE)
)
actions$pid <- if_else(actions$link_m <= LINK_M, near_proj, NA_integer_)
cat(
  "\nActions linked to a project point within", LINK_M, "m:",
  sum(!is.na(actions$pid)), "of", nrow(actions), "\n"
)

# Check on the spatial link: does the action's area name start with the same word as its
# project's name? (Names are free text and absent on many actions.)
first_word <- function(x) tolower(sub("[^[:alnum:]æøåÆØÅ].*$", "", trimws(x)))
name_check <- actions |>
  st_drop_geometry() |>
  filter(!is.na(pid), !is.na(name)) |>
  mutate(agree = first_word(name) == first_word(projects$prosjekt[pid])) |>
  summarise(n_named = n(), share_name_agrees = mean(agree, na.rm = TRUE), .by = type)
cat("\nName agreement between linked actions and their project:\n")
print(as.data.frame(name_check), digits = 3)

## 2. Per project: in, beside or elsewhere ####

locate <- function(x) {
  inside <- st_intersects(x, bogs)
  nb <- st_nearest_feature(x, bogs)
  tibble(
    in_bog_ID = map_int(inside, ~ if (length(.x)) bogs$ID[.x[1]] else NA_integer_),
    near_bog_ID = bogs$ID[nb],
    dist_bog_m = as.numeric(st_distance(x, bogs[nb, ], by_element = TRUE))
  )
}
actions <- bind_cols(actions, locate(actions))
pt <- locate(projects)

proj_act <- actions |>
  st_drop_geometry() |>
  filter(!is.na(pid)) |>
  summarise(
    n_actions = n(),
    act_n_in_bog = sum(!is.na(in_bog_ID)),
    # The raised bog most of the project's actions fall in, else the nearest one.
    act_bog_ID = if (any(!is.na(in_bog_ID))) {
      as.integer(names(which.max(table(in_bog_ID))))
    } else {
      near_bog_ID[which.min(dist_bog_m)]
    },
    act_min_dist_bog_m = min(dist_bog_m),
    # Distance from the project point to its own nearest mapped action: the size of the
    # georeferencing offset of the point, where the actions show where the work is.
    pt_to_actions_m = min(link_m),
    .by = pid
  )

proj <- projects |>
  st_drop_geometry() |>
  select(pid, prosjekt, status, status_group, fylke) |>
  bind_cols(rename_with(pt, ~ paste0("pt_", .x))) |>
  left_join(proj_act, by = "pid") |>
  mutate(
    n_actions = coalesce(n_actions, 0L),
    act_n_in_bog = coalesce(act_n_in_bog, 0L),
    relation = case_when(
      !is.na(pt_in_bog_ID) | act_n_in_bog > 0 ~ "in",
      pmin(pt_dist_bog_m, coalesce(act_min_dist_bog_m, Inf)) <= NEAR_M ~ "beside",
      TRUE ~ "elsewhere"
    ),
    relation = factor(relation, levels = c("in", "beside", "elsewhere")),
    point_outside_actions_in = is.na(pt_in_bog_ID) & act_n_in_bog > 0,
    # The raised-bog polygon the project is read against.
    bog_ID = case_when(
      !is.na(pt_in_bog_ID) ~ pt_in_bog_ID,
      act_n_in_bog > 0 ~ act_bog_ID,
      relation == "beside" & coalesce(act_min_dist_bog_m, Inf) < pt_dist_bog_m ~ act_bog_ID,
      relation == "beside" ~ pt_near_bog_ID,
      TRUE ~ NA_integer_
    )
  )

cat("\nProjects by status and relation to the mapped raised bogs:\n")
print(table(proj$status_group, proj$relation))

georef <- proj |>
  filter(n_actions > 0) |>
  summarise(
    n = n(),
    median_m = median(pt_to_actions_m),
    share_within_250m = mean(pt_to_actions_m <= 250),
    .by = status_group
  )
cat("\nDistance from a project point to its own nearest mapped action:\n")
print(as.data.frame(georef), digits = 3)

## 3. Per bog: protection ####

read_zones <- function(layer) {
  st_read(VERN, layer, quiet = TRUE) |>
    st_make_valid()
}
vern <- read_zones("naturvern_omrade") |>
  mutate(
    vgroup = case_when(
      grepl("^Naturreservat", verneform) ~ "nature reserve",
      grepl("^Nasjonalpark", verneform) ~ "national park",
      grepl("^Landskapsvern", verneform) ~ "landscape protection area",
      TRUE ~ "other protection"
    )
  )
proposed <- read_zones("foreslatt_naturvern_omrade")
cat("\nProtected areas:", nrow(vern), "| proposed:", nrow(proposed), "\n")
VG_LEV <- c("nature reserve", "national park", "landscape protection area", "other protection")

# Hectares of each bog inside the zones, per group of zones. Zones are dissolved per group
# first, so that overlapping protected areas are not counted twice.
ha_inside <- function(zones, by = NULL) {
  zones <- zones[lengths(st_intersects(zones, bogs)) > 0, ]
  zones$g <- if (is.null(by)) "any" else zones[[by]]
  z <- zones |> group_by(g) |> summarise(.groups = "drop")
  st_intersection(select(bogs, ID), z) |>
    mutate(ha = as.numeric(st_area(geom)) / 1e4) |>
    st_drop_geometry() |>
    summarise(ha = sum(ha), .by = c(ID, g))
}
prot_any <- ha_inside(vern) |> select(ID, prot_ha = ha)
prot_grp <- ha_inside(vern, "vgroup") |>
  mutate(g = factor(g, levels = VG_LEV)) |>
  pivot_wider(
    names_from = g, values_from = ha, values_fill = 0,
    names_prefix = "ha_", names_expand = TRUE
  )
prop_any <- ha_inside(proposed) |> select(ID, proposed_ha = ha)

## 3b. Per bog: the survey's conservation value ####

value <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  filter(FTEMA == "9917", grepl("A", M_TYPE)) |>
  transmute(TOT_VURD = as.integer(TOT_VURD))
stopifnot(all(value$TOT_VURD %in% 1:5))
value_bog <- st_intersection(select(bogs, ID), value) |>
  mutate(ha = as.numeric(st_area(geom)) / 1e4) |>
  st_drop_geometry() |>
  summarise(value_score = weighted.mean(TOT_VURD, ha), .by = ID)
stopifnot(nrow(value_bog) == nrow(bogs))
bogs <- left_join(bogs, value_bog, by = "ID")

bogs$dist_protected_m <- as.numeric(
  st_distance(bogs, vern[st_nearest_feature(bogs, vern), ], by_element = TRUE)
)

bog_tbl <- bogs |>
  st_drop_geometry() |>
  select(ID, region, area_ha, class_current, class_mild, class_harsh,
         pbog_current, pbog_mild, pbog_harsh, fate, fate_group, value_score,
         dist_protected_m) |>
  left_join(prot_any, by = "ID") |>
  left_join(prot_grp, by = "ID") |>
  left_join(prop_any, by = "ID") |>
  mutate(
    across(c(prot_ha, proposed_ha, starts_with("ha_")), ~ coalesce(.x, 0)),
    prot_share = pmin(prot_ha / area_ha, 1),
    proposed_share = pmin(proposed_ha / area_ha, 1),
    protected = prot_share >= PROT_SHARE,
    # The protection type that covers at least PROT_SHARE of the bog, strictest first.
    prot_type = case_when(
      !protected ~ "unprotected",
      `ha_nature reserve` / area_ha >= PROT_SHARE ~ "nature reserve",
      `ha_national park` / area_ha >= PROT_SHARE ~ "national park",
      `ha_landscape protection area` / area_ha >= PROT_SHARE ~ "landscape protection area",
      TRUE ~ "other or mixed protection"
    ),
    proposed = !protected & proposed_share >= PROT_SHARE
  ) |>
  select(!c(prot_ha, proposed_ha, starts_with("ha_")))

## 4. Per bog: restoration projects, and the two tables ####

# Projects in and beside each bog, by status group: n_in_completed, n_beside_candidate, ...
proj_counts <- proj |>
  filter(relation %in% c("in", "beside")) |>
  mutate(key = factor(
    paste(relation, status_group, sep = "_"),
    levels = paste(rep(c("in", "beside"), each = 4), STATUS_LEV, sep = "_")
  )) |>
  count(ID = bog_ID, key) |>
  pivot_wider(
    names_from = key, values_from = n, values_fill = 0L,
    names_prefix = "n_", names_expand = TRUE
  )
bog_tbl <- bog_tbl |>
  left_join(proj_counts, by = "ID") |>
  mutate(across(starts_with(c("n_in_", "n_beside_")), ~ coalesce(.x, 0L)))
stopifnot(nrow(bog_tbl) == nrow(bogs), !anyDuplicated(bog_tbl$ID))

write_csv(bog_tbl, file.path(OUT, "bog_restoration_protection.csv"), append = FALSE)

### Restoration: the fate of the raised bogs being restored ####

active_in <- bog_tbl |> filter(n_in_completed + n_in_planned > 0)
cat(
  "\nRaised-bog polygons with completed or planned work in them:",
  nrow(active_in), "\n"
)
print(table(active_in$fate))
cand <- proj |>
  filter(status_group == "candidate", relation %in% c("in", "beside")) |>
  left_join(select(bog_tbl, ID, fate), by = c("bog_ID" = "ID"))
cat("\nCandidate projects in or beside a raised bog, by the bog's fate:\n")
print(table(cand$fate, cand$relation)[, c("in", "beside")])

### Protection: persisting against lost ####

today <- bog_tbl |> filter(!is.na(fate_group))
prot_by_group <- today |>
  summarise(
    n = n(),
    n_protected = sum(protected),
    share_protected = mean(protected),
    share_any_overlap = mean(prot_share > 0),
    area_share_protected = sum(prot_share * area_ha) / sum(area_ha),
    n_proposed = sum(proposed),
    median_bog_ha = median(area_ha),
    .by = fate_group
  )
cat("\nProtection (>=", PROT_SHARE, "of the bog's area inside a protected area):\n")
print(as.data.frame(prot_by_group), digits = 3)

# The 2 x 2 table is ordered so that an odds ratio above 1 means the persisting bogs are
# MORE often protected.
tab2 <- table(
  factor(today$fate_group, levels = c("persists under SSP1-2.6", "lost under both")),
  factor(today$protected, levels = c(TRUE, FALSE))
)
ft <- fisher.test(tab2)

# Within survey regions: Mantel-Haenszel over the regions where both groups and both
# protection states occur (a region without either contributes no information). On the
# 2026-12-21 data that is two regions (Akershus-Ostfold-Vestfold and Hedmark): no bog in
# Namdalen/Fosen, Nordland or Sorlandet is protected, and Telemark/Buskerud has no
# persisting bog. mh_n_regions in the summary carries the count.
by_region <- today |>
  summarise(n = n(), n_protected = sum(protected), .by = c(region, fate_group)) |>
  arrange(region, fate_group)
informative <- today |>
  group_by(region) |>
  filter(n_distinct(fate_group) == 2, n_distinct(protected) == 2) |>
  ungroup()
mh <- mantelhaen.test(
  table(
    factor(informative$fate_group, levels = c("persists under SSP1-2.6", "lost under both")),
    factor(informative$protected, levels = c(TRUE, FALSE)),
    informative$region
  ),
  exact = TRUE
)

# NOT REPORTED: the same with bog size, which matters for whether a bog was protected.
lr <- glm(
  protected ~ I(fate_group == "persists under SSP1-2.6") + log(area_ha) + region,
  family = binomial, data = today
)
lr_persist <- summary(lr)$coefficients[2, ]

cat(
  "\nFisher: OR", round(ft$estimate, 2), "(", round(ft$conf.int, 2), ") p", signif(ft$p.value, 2),
  "\nMantel-Haenszel within", n_distinct(informative$region), "regions: OR",
  round(mh$estimate, 2), "(", round(mh$conf.int, 2), ") p", signif(mh$p.value, 2),
  "\nLogistic, persists | log(area) + region:", round(lr_persist[["Estimate"]], 2),
  "SE", round(lr_persist[["Std. Error"]], 2), "\n"
)

### Conservation value: persisting against lost ####

value_by_group <- today |>
  summarise(n = n(), mean = mean(value_score), median = median(value_score), .by = fate_group)
wt <- wilcox.test(value_score ~ fate_group, data = today, exact = FALSE)
# Within survey regions (persistence and survey practice both differ by region).
value_lm <- summary(lm(
  value_score ~ I(fate_group == "persists under SSP1-2.6") + region,
  data = today
))$coefficients[2, ]
cat("\nConservation value (1 = highest), by fate group:\n")
print(as.data.frame(value_by_group), digits = 3)
cat("Wilcoxon p", signif(wt$p.value, 2), "| within region, persists:",
    round(value_lm[["Estimate"]], 2), "SE", round(value_lm[["Std. Error"]], 2), "\n")

### Summary ####

# One long table: quantity, group, value. Stable in shape from run to run, so RUNALL can
# diff it (SUMMARY_FILES in R/config.R).
q <- function(quantity, group, value) {
  tibble(quantity = quantity, group = as.character(group), value = as.numeric(value))
}
rel_counts <- proj |> count(status_group, relation, .drop = FALSE)
summary_tbl <- bind_rows(
  # Register
  q("projects", proj |> count(status_group) |> pull(status_group), proj |> count(status_group) |> pull(n)),
  q("actions", "all", nrow(actions)),
  q("actions_linked", "all", sum(!is.na(actions$pid))),
  q("share_actions_in_raised_bog", "all", mean(!is.na(actions$in_bog_ID))),
  q("share_name_agrees", name_check$type, name_check$share_name_agrees),
  q("median_point_to_action_m", georef$status_group, georef$median_m),
  q("share_point_within_250m_of_action", georef$status_group, georef$share_within_250m),
  q("projects_point_outside_actions_in", "all", sum(proj$point_outside_actions_in)),
  # Restoration against fate
  q(
    paste0("projects_", rel_counts$relation),
    rel_counts$status_group,
    rel_counts$n
  ),
  q(
    "bogs_completed_or_planned_in",
    FATE_LEV,
    as.integer(table(factor(active_in$fate, levels = FATE_LEV)))
  ),
  q(
    "bogs_completed_or_planned_in_or_beside",
    FATE_LEV,
    bog_tbl |>
      filter(n_in_completed + n_in_planned + n_beside_completed + n_beside_planned > 0) |>
      pull(fate) |>
      factor(levels = FATE_LEV) |>
      table() |>
      as.integer()
  ),
  q(
    "candidate_projects_in_or_beside",
    FATE_LEV,
    as.integer(table(factor(cand$fate, levels = FATE_LEV)))
  ),
  q("bogs_candidate_in_or_beside", "all", n_distinct(cand$bog_ID)),
  q(
    "bogs_completed_in_nature_reserve",
    "all",
    sum(bog_tbl$n_in_completed > 0 & bog_tbl$prot_type == "nature reserve")
  ),
  q("bogs_completed_in", "all", sum(bog_tbl$n_in_completed > 0)),
  # Protection
  q("bogs_by_prot_type", names(table(bog_tbl$prot_type)), as.integer(table(bog_tbl$prot_type))),
  q("bogs_proposed", "all", sum(bog_tbl$proposed)),
  prot_by_group |>
    pivot_longer(!fate_group, names_to = "quantity") |>
    transmute(quantity, group = fate_group, value),
  by_region |>
    pivot_longer(c(n, n_protected), names_to = "quantity") |>
    transmute(quantity = paste0(quantity, "_by_region"), group = paste(region, fate_group, sep = " | "), value),
  q(
    "median_dist_protected_km",
    sort(unique(bog_tbl$region)),
    bog_tbl |> summarise(d = median(dist_protected_m) / 1000, .by = region) |> arrange(region) |> pull(d)
  ),
  q("fisher_or", "all", ft$estimate),
  q("fisher_or_lo", "all", ft$conf.int[1]),
  q("fisher_or_hi", "all", ft$conf.int[2]),
  q("fisher_p", "all", ft$p.value),
  q("mh_or", "all", mh$estimate),
  q("mh_or_lo", "all", mh$conf.int[1]),
  q("mh_or_hi", "all", mh$conf.int[2]),
  q("mh_p", "all", mh$p.value),
  q("mh_n_regions", "all", n_distinct(informative$region)),
  q("logit_persist_coef", "all", lr_persist[["Estimate"]]),
  q("logit_persist_se", "all", lr_persist[["Std. Error"]]),
  q("value_mean", value_by_group$fate_group, value_by_group$mean),
  q("value_median", value_by_group$fate_group, value_by_group$median),
  q("value_wilcox_p", "all", wt$p.value),
  q("value_region_coef", "all", value_lm[["Estimate"]]),
  q("value_region_se", "all", value_lm[["Std. Error"]])
)
write_csv(summary_tbl, file.path(OUT, "restoration_protection_summary.csv"), append = FALSE)
print(summary_tbl, n = Inf)

# sessionInfo ####
sessionInfo()
