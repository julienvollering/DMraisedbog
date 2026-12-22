# Lyngstad assessment attributes against the projected fate of the raised bogs (exploratory) ####

# PURPOSE: Are the raised bogs that persist under SSP1-2.6 in better shape than those lost
# under both scenarios? Looks for a condition / impact (påvirkning, tilstand) assessment in
# the Lyngstad attributes and cross-tabulates it against the polygon fates of the scenario
# figure (output/pl2/bog_restoration_protection.csv, pl2_restorationProtection.R).
#
# RESOLVED 2026-12-21: TOT_VURD is NOT påvirkning/tilstand. In @lyngstadKartleggingAvTypisk2015
# (appendix tables of myrmassiv) the per-part columns are "Verdivurdering [B]" (= TOT_VURD)
# and "Tolkingssikkerhet [B]" (= TOLK_SIK), both on kodetype B (1 = very good/high, 5 = very
# poor/low). P/T is assessed per locality (myrkompleks) only, in the report's Table 4, with
# Nb (natural-habitat value A/B/C); neither is in the geodata. So below, TOT_VURD reads as
# the conservation value of each mire part.
#
# What the attributes are (from the data alone):
#  - FTEMA 9916 = mire-complex outline (one per MYRID), with no assessment; FTEMA 9917 =
#    mire part (myrdel), with M_TYPE, TOT_VURD (1-5), VURD (0-9), TOLK_SIK (1-5; probably
#    tolkningssikkerhet, interpretation certainty) and structure codes (H_STRUKT,
#    STRUKT1-5). No P7T column exists in any of the nine files.
#  - So every assessment is at the part level, and it varies within a complex.
#  - lyngstad-MTYPE_A (the ID of the fates) is the union of all parts with an A in M_TYPE,
#    cast to contiguous polygons, so a bog polygon can hold several A parts; values are
#    area-weighted over the A parts that fall in it. The complex-level reading takes all
#    9917 parts of the bog's MYRID(s).

library(sf)
library(dplyr)
library(tidyr)
library(readr)
library(purrr)

GPKG <- "data/DMraisedbog.gpkg"

parts <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  filter(FTEMA == "9917") |>
  mutate(
    across(c(TOT_VURD, VURD, TOLK_SIK), as.integer),
    part_ha = as.numeric(st_area(geom)) / 1e4,
    myr = paste(fileindex, MYRID, sep = "_"),
    is_A = grepl("A", M_TYPE)
  )
bogs <- st_read(GPKG, "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(25833) |>
  st_make_valid() |>
  mutate(ID = row_number())
fate <- read_csv("output/pl2/bog_restoration_protection.csv", show_col_types = FALSE)

## Raised-bog level: the A parts inside each bog polygon ####

# Area of each A part inside each bog polygon (parts and polygons should nest exactly).
ov <- st_intersection(select(bogs, ID), filter(parts, is_A) |> select(myr, TOT_VURD, VURD, TOLK_SIK, M_TYPE)) |>
  mutate(ha = as.numeric(st_area(geom)) / 1e4) |>
  st_drop_geometry() |>
  filter(ha > 0.01)
bog_attr <- ov |>
  summarise(
    n_parts = n(),
    tot_vurd = weighted.mean(TOT_VURD, ha),
    tot_vurd_mode = TOT_VURD[which.max(ha)],
    tolk_sik = weighted.mean(TOLK_SIK, ha),
    vurd_mode = VURD[which.max(ha)],
    tot_vurd_range = max(TOT_VURD) - min(TOT_VURD),
    myrs = paste(unique(myr), collapse = ";"),
    .by = ID
  )
cat("Bog polygons with A parts found:", nrow(bog_attr), "of", nrow(bogs), "\n")
cat("Bogs whose A parts disagree on TOT_VURD:", mean(bog_attr$tot_vurd_range > 0), "\n")

## Complex level: all parts of the bog's mire complex ####

myr_attr <- parts |>
  st_drop_geometry() |>
  summarise(
    myr_tot_vurd = weighted.mean(TOT_VURD, part_ha),
    myr_share_A = sum(part_ha[is_A]) / sum(part_ha),
    myr_ha = sum(part_ha),
    .by = myr
  )
bog_myr <- ov |>
  summarise(ha = sum(ha), .by = c(ID, myr)) |>
  slice_max(ha, n = 1, by = ID, with_ties = FALSE) |>
  left_join(myr_attr, by = "myr") |>
  select(ID, myr, myr_tot_vurd, myr_share_A, myr_ha)

d <- fate |>
  select(ID, region, area_ha, fate, fate_group, pbog_current, protected) |>
  left_join(bog_attr, by = "ID") |>
  left_join(bog_myr, by = "ID")

## Cross-tabulations against fate ####

today <- d |> filter(!is.na(fate_group), !is.na(tot_vurd_mode))
cat("\nTOT_VURD (largest A part) by fate group, counts and column shares:\n")
tab <- table(today$tot_vurd_mode, today$fate_group)
print(tab)
print(round(prop.table(tab, 2), 2))
cat("\nVURD (largest A part) by fate group:\n")
tab_v <- table(today$vurd_mode, today$fate_group)
print(tab_v)
print(round(prop.table(tab_v, 2), 2))
cat("\nMeans by fate group:\n")
today |>
  summarise(
    n = n(),
    tot_vurd = mean(tot_vurd),
    tolk_sik = mean(tolk_sik),
    myr_tot_vurd = mean(myr_tot_vurd, na.rm = TRUE),
    myr_share_A = mean(myr_share_A, na.rm = TRUE),
    .by = fate_group
  ) |>
  as.data.frame() |>
  print(digits = 3)
cat("\nWilcoxon, TOT_VURD (area-weighted) persists vs lost:\n")
print(wilcox.test(tot_vurd ~ fate_group, data = today))
cat("\nWithin region (TOT_VURD mean by region x fate group):\n")
today |>
  summarise(n = n(), tot_vurd = mean(tot_vurd), .by = c(region, fate_group)) |>
  arrange(region, fate_group) |>
  as.data.frame() |>
  print(digits = 3)
cat("\nOrdinal check, per region: TOT_VURD ~ persists + region (linear):\n")
print(round(summary(lm(tot_vurd ~ fate_group + region, data = today))$coefficients[1:2, ], 3))
cat("\nTOT_VURD against TOLK_SIK and log area (is it a quality score or a certainty/size score?):\n")
print(round(cor(cbind(tot_vurd = today$tot_vurd, tolk_sik = today$tolk_sik, log_ha = log(today$area_ha), pbog = today$pbog_current), method = "spearman"), 2))
cat("\nTOT_VURD by protection:\n")
print(table(today$tot_vurd_mode, today$protected))
cat("\nTOT_VURD by survey region (all classified bogs):\n")
print(table(d$region, d$tot_vurd_mode))

write_csv(d, "output/explore_restoration/bog_lyngstad_condition.csv", append = FALSE)

## Check list for JV: is TOT_VURD condition (P/T) or conservation value? ####

# Both are 5-point scales with 1 = best (JV, 2026-12-21). Locality names are on the complex
# outlines (FTEMA 9916, LOK). For complexes whose raised-bog parts all carry one TOT_VURD,
# list name, region and score, so the value can be compared with the published locality
# tables of the Lyngstad reports, which give both assessments. Scores 1 and 5 discriminate
# best; a few per region and score.
# M_TYPE digit for raised bogs (JV): A1 concentric, A3 eccentric, A4/A5 plateau.
MORPH <- c("1" = "concentric", "3" = "eccentric", "4" = "plateau", "5" = "plateau")
REGION <- c(
  "1" = "Hedmark 2012", "2" = "Hedmark 2012", "3" = "Akershus, Østfold, Vestfold",
  "4" = "Hedmark 2015", "5" = "Hedmark 2015", "6" = "Sørlandet",
  "7" = "Telemark, Buskerud", "8" = "Nordland", "9" = "Namdalen, Fosen"
)
names_myr <- st_read(GPKG, "lyngstad-polygons", quiet = TRUE) |>
  st_drop_geometry() |>
  filter(FTEMA == "9916") |>
  # Some source files are Latin-1, the others UTF-8; the names arrive mixed.
  transmute(
    myr = paste(fileindex, MYRID, sep = "_"),
    LOK = if_else(validUTF8(LOK), LOK, iconv(LOK, "latin1", "UTF-8"))
  )
check <- parts |>
  st_drop_geometry() |>
  summarise(
    region = REGION[[fileindex[1]]],
    MYRID = MYRID[1],
    n_parts = n(),
    n_A_parts = sum(is_A),
    A_tot_vurd = paste(sort(unique(TOT_VURD[is_A])), collapse = "/"),
    all_tot_vurd = paste(sort(unique(TOT_VURD)), collapse = "/"),
    morphology = paste(sort(unique(MORPH[substr(M_TYPE[is_A], 2, 2)])), collapse = "/"),
    complex_ha = round(sum(part_ha), 1),
    .by = myr
  ) |>
  filter(n_A_parts > 0, !grepl("/", A_tot_vurd)) |>
  left_join(names_myr, by = "myr") |>
  filter(!is.na(LOK))
set.seed(1)
check_list <- check |>
  filter(A_tot_vurd %in% c("1", "5")) |>
  group_by(region, A_tot_vurd) |>
  slice_sample(n = 3) |>
  ungroup() |>
  arrange(region, A_tot_vurd, LOK) |>
  select(region, LOK, MYRID, A_tot_vurd, all_tot_vurd, morphology, complex_ha, n_parts)
cat("\nCheck list (raised-bog parts uniform in TOT_VURD, scores 1 and 5):\n")
print(as.data.frame(check_list), row.names = FALSE)
write_csv(check_list, "output/explore_restoration/lyngstad_totvurd_check.csv", append = FALSE)

# Morphology against fate (largest A part's M_TYPE digit).
morph <- ov |>
  slice_max(ha, n = 1, by = ID, with_ties = FALSE) |>
  transmute(ID, morphology = MORPH[substr(M_TYPE, 2, 2)]) |>
  right_join(today, by = "ID")
cat("\nMorphology by fate group:\n")
print(table(morph$morphology, morph$fate_group, useNA = "ifany"))

# sessionInfo ####
sessionInfo()
