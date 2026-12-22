# Are the raised bogs that persist less protected than those at risk? (exploratory) ####

# PURPOSE: Overlays Miljødirektoratet's protected areas (naturvernområder, current and
# proposed; snapshot 2026-12-21) on the Lyngstad raised-bog polygons and compares protection
# between the polygons that stay raised bog under SSP1-2.6 and those lost under both
# scenarios (the polygon fates of the ms scenario figure). Also reads protection for the
# raised bogs with restoration work (R/archive/explore_restorationOverlay.R).
#
# Unit: one Lyngstad M_TYPE A polygon (ID = row of lyngstad-MTYPE_A). A polygon counts as
# protected if at least PROT_SHARE of its area is inside a protected area; the share itself
# is also kept. Persistence is clustered in the cooler parts of the survey (notebook
# 2026-11-19), and protection history differs by county, so the comparison is also made
# within Lyngstad survey regions.

library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)
library(ggplot2)
library(patchwork)

GPKG <- "data/DMraisedbog.gpkg"
DIR_VERN <- "data/Miljodirektoratet/naturvern_20261221"
OUT <- "output/explore_restoration"
PROT_SHARE <- 0.5

## Load ####

read_pages <- function(prefix) {
  list.files(DIR_VERN, paste0("^", prefix, "_\\d{3}\\.geojson$"), full.names = TRUE) |>
    map(~ st_read(.x, quiet = TRUE) |> mutate(across(!geometry, as.character))) |>
    bind_rows() |>
    st_set_crs(25833) |>
    st_make_valid()
}
vern <- read_pages("naturvern_omrade")
proposed <- read_pages("foreslatt_naturvern_omrade")
cat("Protected areas:", nrow(vern), "| proposed:", nrow(proposed), "\n")
print(as.data.frame(count(st_drop_geometry(vern), verneform, sort = TRUE)))

# Protection type, grouped. Nature reserves are the strict form for mires (no drainage,
# no peat cutting); national parks and landscape protection areas protect the landscape
# and allow more; the rest are small species or biotope protections.
vern <- vern |>
  mutate(vgroup = case_when(
    grepl("^Naturreservat", verneform) ~ "nature reserve",
    grepl("^Nasjonalpark", verneform) ~ "national park",
    grepl("^Landskapsvern", verneform) ~ "landscape protection area",
    TRUE ~ "other protection"
  ))
VG_LEV <- c("nature reserve", "national park", "landscape protection area", "other protection")

bogs <- st_read(GPKG, "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  mutate(ID = row_number(), area_ha = as.numeric(st_area(geom)) / 1e4)

# Lyngstad survey region (the source file of the survey), by largest overlap.
lyng_all <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  select(fileindex)
REGION <- c(
  "1" = "Hedmark", "2" = "Hedmark", "3" = "Akershus, Østfold, Vestfold",
  "4" = "Hedmark", "5" = "Hedmark", "6" = "Sørlandet", "7" = "Telemark, Buskerud",
  "8" = "Nordland", "9" = "Namdalen, Fosen"
)
bogs$region <- REGION[st_join(bogs, lyng_all, largest = TRUE)$fileindex]

fate <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE) |>
  mutate(fate = case_when(
    class_current != "bog" ~ "not predicted raised bog today",
    class_mild == "bog" & class_harsh == "bog" ~ "raised bog under both",
    class_mild == "bog" ~ "raised bog under SSP1-2.6 only",
    class_harsh == "bog" ~ "raised bog under SSP3-7.0 only",
    TRUE ~ "lost under both"
  ))

## Share of each bog inside protected areas ####

share_in <- function(zones, by = NULL) {
  zones <- zones[lengths(st_intersects(zones, bogs)) > 0, ]
  if (is.null(by)) zones$g <- "any" else zones$g <- zones[[by]]
  # Dissolve per group first, so overlapping protected areas are not counted twice.
  z <- zones |> group_by(g) |> summarise(.groups = "drop")
  st_intersection(select(bogs, ID), z) |>
    mutate(a = as.numeric(st_area(geom)) / 1e4) |>
    st_drop_geometry() |>
    summarise(a = sum(a), .by = c(ID, g))
}
prot_any <- share_in(vern) |> select(ID, prot_ha = a)
prot_grp <- share_in(vern, "vgroup") |>
  pivot_wider(names_from = g, values_from = a, values_fill = 0, names_prefix = "ha_")
prop_any <- share_in(proposed) |> select(ID, proposed_ha = a)
# A protection type that touches no bog gives no column; add it as zero.
for (v in paste0("ha_", VG_LEV)) if (!v %in% names(prot_grp)) prot_grp[[v]] <- 0

# The strictest protection over the larger part of the bog decides the polygon's type.
bog_prot <- bogs |>
  st_drop_geometry() |>
  left_join(prot_any, by = "ID") |>
  left_join(prot_grp, by = "ID") |>
  left_join(prop_any, by = "ID") |>
  mutate(
    across(c(prot_ha, proposed_ha, starts_with("ha_")), ~ coalesce(.x, 0)),
    prot_share = pmin(prot_ha / area_ha, 1),
    proposed_share = pmin(proposed_ha / area_ha, 1),
    protected = prot_share >= PROT_SHARE,
    prot_type = case_when(
      !protected ~ "unprotected",
      coalesce(`ha_nature reserve`, 0) / area_ha >= PROT_SHARE ~ "nature reserve",
      coalesce(`ha_national park`, 0) / area_ha >= PROT_SHARE ~ "national park",
      coalesce(`ha_landscape protection area`, 0) / area_ha >= PROT_SHARE ~
        "landscape protection area",
      TRUE ~ "other / mixed protection"
    ),
    proposed = !protected & proposed_share >= PROT_SHARE
  ) |>
  left_join(select(fate, ID, fate, pbog_current, pbog_mild, bio10_current), by = "ID") |>
  mutate(fate = coalesce(fate, "not classified"))

## Persistent against at-risk ####

# The contrast of the question: present-day predicted raised bogs that stay raised bog under
# SSP1-2.6 against those lost under both. (No polygon stays raised bog under SSP3-7.0 alone
# in numbers worth a group.)
today <- bog_prot |>
  filter(fate %in% c("raised bog under both", "raised bog under SSP1-2.6 only",
                     "lost under both")) |>
  mutate(group = if_else(fate == "lost under both", "lost under both",
                         "persists under SSP1-2.6"))

summ <- function(d) {
  d |> summarise(
    n = n(),
    n_protected = sum(protected),
    share_protected = mean(protected),
    share_nature_reserve = mean(prot_type == "nature reserve"),
    share_proposed = mean(proposed),
    # Sensitivity to the threshold: any overlap, and at least 10% of the bog.
    share_any_overlap = mean(prot_share > 0),
    share_protected_10pct = mean(prot_share >= 0.1),
    area_share_protected = sum(prot_share * area_ha) / sum(area_ha),
    median_bog_ha = median(area_ha),
    total_ha = sum(area_ha)
  )
}
tab_fate <- bog_prot |>
  group_by(fate) |>
  summ() |>
  bind_rows(today |> group_by(fate = group) |> summ())
cat("\nProtection of the raised-bog polygons by their fate (polygon protected if >=",
    PROT_SHARE, "of its area is inside a protected area):\n")
print(as.data.frame(tab_fate), digits = 3)
write_csv(tab_fate, file.path(OUT, "protection_by_fate.csv"), append = FALSE)

ft <- fisher.test(table(today$group, today$protected))
cat("\nFisher test, protected vs persists/lost: odds ratio", round(ft$estimate, 2),
    "CI", round(ft$conf.int, 2), "p", signif(ft$p.value, 2), "\n")

# Within survey regions (persistence is regional; so may protection be). Mantel-Haenszel
# over regions where both groups occur.
tab_region <- today |>
  group_by(region, group) |>
  summarise(n = n(), share_protected = mean(protected), .groups = "drop") |>
  pivot_wider(names_from = group, values_from = c(n, share_protected))
cat("\nBy Lyngstad survey region:\n")
print(as.data.frame(tab_region), digits = 3)
write_csv(tab_region, file.path(OUT, "protection_by_region.csv"), append = FALSE)
both <- today |>
  group_by(region) |>
  filter(n_distinct(group) == 2, n_distinct(protected) == 2) |>
  ungroup()
if (n_distinct(both$region) >= 2) {
  mh <- mantelhaen.test(table(both$group, both$protected, both$region), exact = TRUE)
  cat("Mantel-Haenszel within regions: common odds ratio", round(mh$estimate, 2),
      "CI", round(mh$conf.int, 2), "p", signif(mh$p.value, 2), "\n")
}

# Size matters for whether a bog was protected and for how the projection reads it.
lr <- glm(protected ~ group + log(area_ha) + region, family = binomial, data = today)
cat("\nLogistic: protected ~ persists + log(area) + region\n")
print(round(summary(lr)$coefficients, 3))

tab_type <- today |>
  count(group, prot_type) |>
  group_by(group) |>
  mutate(share = n / sum(n)) |>
  ungroup()
write_csv(tab_type, file.path(OUT, "protection_type_by_fate.csv"), append = FALSE)

## Restored bogs and candidate projects ####

proj <- read_csv(file.path(OUT, "projects_overlay.csv"), show_col_types = FALSE) |>
  filter(!is.na(bog_ID)) |>
  left_join(select(bog_prot, ID, protected, prot_type, proposed), by = c("bog_ID" = "ID"))
tab_restored <- proj |>
  mutate(link = if_else(
    relation %in% c("point in raised bog", "actions in raised bog, point outside"),
    "in raised bog", "beside raised bog"
  )) |>
  distinct(status_group, link, bog_ID, fate, prot_type, proposed) |>
  count(status_group, link, fate, prot_type, proposed)
cat("\nRaised bogs with restoration projects (distinct bogs), by fate and protection:\n")
print(as.data.frame(tab_restored))
write_csv(tab_restored, file.path(OUT, "protection_restored_bogs.csv"), append = FALSE)

write_csv(bog_prot, file.path(OUT, "bog_protection.csv"), append = FALSE)

## Figure ####

FATE_COL <- c(
  "raised bog under both" = "#2b6a3f",
  "raised bog under SSP1-2.6 only" = "#e69f00",
  "raised bog under SSP3-7.0 only" = "#6a3d9a",
  "lost under both" = "#b2182b",
  "not predicted raised bog today" = "grey55",
  "not classified" = "grey80"
)
TYPE_COL <- c(
  "nature reserve" = "#1b7837", "national park" = "#5aae61",
  "landscape protection area" = "#a6dba0", "other / mixed protection" = "#d9f0d3",
  "unprotected" = "grey80"
)
pA <- today |>
  mutate(prot_type = factor(prot_type, levels = names(TYPE_COL))) |>
  ggplot(aes(y = group, fill = prot_type)) +
  geom_bar(position = position_fill(reverse = TRUE)) +
  geom_text(
    data = count(today, group),
    aes(x = 1.02, y = group, label = paste("n =", n)),
    inherit.aes = FALSE, hjust = 0, size = 2.8
  ) +
  scale_fill_manual(values = TYPE_COL, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = scales::percent, expand = expansion(c(0, 0.15))) +
  labs(title = "A", x = "share of raised-bog polygons predicted raised bog today", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
pB <- today |>
  ggplot(aes(region, fill = group)) +
  geom_bar(aes(alpha = protected), position = position_dodge2(preserve = "single")) +
  scale_fill_manual(values = c("lost under both" = "#b2182b",
                               "persists under SSP1-2.6" = "#e69f00"), name = NULL) +
  scale_alpha_manual(values = c(`FALSE` = 0.35, `TRUE` = 1),
                     labels = c("unprotected", "protected"), name = NULL) +
  labs(title = "B", x = NULL, y = "raised-bog polygons") +
  coord_flip() +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
ggsave(file.path(OUT, "protection_by_fate.png"), pA / pB + plot_layout(heights = c(1, 2)),
       width = 7.5, height = 7, dpi = 200, bg = "white")

# sessionInfo ####
sessionInfo()
