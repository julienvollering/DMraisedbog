# PURPOSE: Present-day dryness index (PET/P) at Norwegian raised bogs and at the training
# rows, to compare our projections against the PET/P = 1 raised-bog boundary of
# van der Velde et al. (2021). Exploratory; not part of RUNALL.
#
# van der Velde et al. find that the European boundary between landscapes with and
# without raised bogs coincides with a long-term PET/P of about 1, and that raised bogs
# are likely to disappear where PET/P rises above 1. CHELSA-BIOCLIM+ has no projected PET
# (Brun et al. 2022), so this script answers the present-day question only: how far below
# 1 do Norwegian raised bogs sit today? If they sit far below it, the threshold rule
# cannot register the losses our model projects, and the two disagree on mechanism
# (water balance vs summer heat).
#
# Inputs: CHELSA v2.1 1981-2010 petmean and cmimean (monthly means, read as a Europe
# window straight from the CHELSA server; nothing is written to data/), local bio12,
# Lyngstad type-A polygons, the polygon scenario comparison, the modelling frame.
# Outputs: output/explore_dryness/
#
# Caveat: CHELSA PET is Penman-Monteith; van der Velde et al. computed their own PET, so
# the value 1 is approximate on this scale.

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(sf)
library(terra)

OUT <- "output/explore_dryness"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

## Present-day PET and P over a Europe window ####

CHELSA <- "/vsicurl/https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim"
window <- ext(-25, 45, 34, 72)

petmean <- rast(file.path(CHELSA, "petmean/1981-2010/CHELSA_petmean_1981-2010_V.2.1.tif")) |>
  crop(window)
cmimean <- rast(file.path(CHELSA, "cmimean/1981-2010/CHELSA_cmimean_1981-2010_V.2.1.tif")) |>
  crop(window)
bio12 <- rast("data/CHELSA/1981-2010/CHELSA_bio12_1981-2010_V.2.1.tif") |>
  crop(window)

# Scale factors as stored in the files (terra applies them on read).
print(scoff(petmean))
print(scoff(cmimean))
print(scoff(bio12))

clim <- c(petmean, cmimean, bio12)
names(clim) <- c("pet_month", "cmi_month", "p_year")
clim$pet_year <- clim$pet_month * 12
clim$dryness <- clim$pet_year / clim$p_year

# Consistency: 12 x cmimean should be close to P - PET if the units line up.
chk <- spatSample(clim, 5000, na.rm = TRUE, method = "random") |>
  mutate(cmi_year = 12 * cmi_month, p_minus_pet = p_year - pet_year)
cat("Unit check, median of 12*cmimean and of P - PET:",
  round(median(chk$cmi_year)), round(median(chk$p_minus_pet)), "\n")

## Values at the Lyngstad polygons (centroids) ####

poly <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE)
lyngstad <- st_read("data/DMraisedbog.gpkg", layer = "lyngstad-MTYPE_A", quiet = TRUE) |>
  st_transform(4326)
stopifnot(max(poly$ID) <= nrow(lyngstad))

lyn <- lyngstad[poly$ID, ] |>
  st_centroid() |>
  vect() |>
  extract(x = clim[[c("p_year", "pet_year", "dryness")]]) |>
  as_tibble() |>
  select(-ID) |>
  bind_cols(poly) |>
  mutate(group = case_when(
    class_current != "bog" ~ "not bog today",
    class_mild == "bog" ~ "bog today, persists (SSP1-2.6)",
    class_mild == "nonpeat" ~ "bog today, lost (SSP1-2.6)",
    TRUE ~ "bog today, other peat (SSP1-2.6)"
  ))
write_csv(lyn, file.path(OUT, "dryness_lyngstad_polygons.csv"), append = FALSE)

## Values at the training rows (current climate) ####

frame <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE) |>
  filter(scenario == "current") |>
  select(response, dataset, x, y)
pts <- vect(frame, geom = c("x", "y"), crs = "EPSG:3035") |>
  project("EPSG:4326")
trn <- extract(clim[[c("p_year", "pet_year", "dryness")]], pts) |>
  as_tibble() |>
  select(-ID) |>
  bind_cols(frame)

## Summaries ####

summarise_dryness <- function(df) {
  df |>
    summarise(
      n = n(),
      n_na = sum(is.na(dryness)),
      p_median = median(p_year, na.rm = TRUE),
      pet_median = median(pet_year, na.rm = TRUE),
      dryness_q05 = quantile(dryness, 0.05, na.rm = TRUE),
      dryness_median = median(dryness, na.rm = TRUE),
      dryness_q95 = quantile(dryness, 0.95, na.rm = TRUE),
      dryness_max = max(dryness, na.rm = TRUE),
      share_ge_1 = mean(dryness >= 1, na.rm = TRUE),
      .groups = "drop"
    )
}

summ <- bind_rows(
  lyn |> mutate(set = "Lyngstad polygons", stratum = "all") |>
    group_by(set, stratum) |> summarise_dryness(),
  lyn |> mutate(set = "Lyngstad polygons", stratum = group) |>
    group_by(set, stratum) |> summarise_dryness(),
  trn |> mutate(set = paste("training", dataset), stratum = response) |>
    group_by(set, stratum) |> summarise_dryness()
)
write_csv(summ, file.path(OUT, "dryness_summary.csv"), append = FALSE)
print(summ, width = Inf)

# Persist vs lost: does dryness separate them the way gdd10 does (AUC 0.97)?
two <- lyn |> filter(grepl("persists|lost", group))
y <- grepl("persists", two$group)
r <- rank(-two$dryness)
auc_wet <- (sum(r[y]) - sum(y) * (sum(y) + 1) / 2) / (sum(y) * sum(!y))
cat("AUC, persisting polygons ranked as wetter (lower PET/P):", round(auc_wet, 3), "\n")

## Figure ####

fig <- bind_rows(
  lyn |> transmute(set = "Norway: Lyngstad raised bogs", dryness),
  trn |> filter(response == "bog") |>
    transmute(set = paste0("Training bogs (", dataset, ")"), dryness),
  trn |> filter(response != "bog") |>
    transmute(set = paste0("Training non-bog (", dataset, ")"), dryness)
) |>
  filter(!is.na(dryness))

p <- ggplot(fig, aes(dryness, after_stat(density))) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "grey40") +
  geom_vline(xintercept = 1, colour = "firebrick", linetype = 2) +
  facet_wrap(~set, ncol = 1, scales = "free_y") +
  coord_cartesian(xlim = c(0, 1.6)) +
  labs(
    x = "PET / P, 1981-2010 (CHELSA v2.1)", y = NULL,
    caption = "Dashed: raised-bog boundary of van der Velde et al. (2021)"
  ) +
  theme_bw()
ggsave(file.path(OUT, "dryness_histograms.png"), p, width = 6, height = 8, dpi = 150)

# sessionInfo ####

sessionInfo()
