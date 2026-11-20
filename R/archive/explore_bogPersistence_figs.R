# Figures for explore_bogPersistence.R ####

# PURPOSE: Plots the outputs of R/archive/explore_bogPersistence.R (reads its CSVs / RDS only).

library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)

OUT <- "output/explore_persistence"
GCOL <- c(persist = "#2b6a3f", lost = "#b5651d", otherpeat = "grey50")
GROUP_ORDER <- c("summer_heat", "winter_cold", "annual_temp_season", "precipitation",
  "snow", "npp", "terrain", "paleo")

## Univariate differences ####
smd <- read_csv(file.path(OUT, "univariate_differences.csv"), show_col_types = FALSE)
top <- smd |>
  group_by(variable) |>
  filter(any(auc_dist > 0.25)) |>
  ungroup() |>
  mutate(variable = reorder(variable, -abs(smd), max))
p1 <- ggplot(top, aes(smd, variable, colour = what)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(size = 2) +
  labs(x = "standardised difference, persist - lost", y = NULL, colour = NULL,
    title = "Variables with |AUC - 0.5| > 0.25") +
  theme_bw(9)
ggsave(file.path(OUT, "univariate_differences.png"), p1, width = 5, height = 6, dpi = 200)

## Where the two groups sit in summer-heat space ####
pr <- readRDS(file.path(OUT, "polygons.rds"))
d <- tibble(
  group = pr$poly$group,
  now = pr$pnow$gdd10, fut = pr$pfut$gdd10,
  elev = pr$pnow$elevation, pbog_fut = pr$poly$pbog_mild
)
p2 <- ggplot(d, aes(now, fut, colour = group)) +
  geom_abline(colour = "grey70") +
  geom_point(alpha = 0.7, size = 1.2) +
  scale_colour_manual(values = GCOL) +
  labs(x = "gdd10, 1981-2010", y = "gdd10, SSP1-2.6 2071-2100", colour = NULL) +
  theme_bw(9)
p3 <- ggplot(d, aes(fut, pbog_fut, colour = group)) +
  geom_point(alpha = 0.7, size = 1.2) +
  scale_colour_manual(values = GCOL) +
  labs(x = "gdd10, SSP1-2.6", y = "polygon P(bog), SSP1-2.6", colour = NULL) +
  theme_bw(9)
ggsave(file.path(OUT, "gdd10_space.png"), p2 + p3 + plot_layout(guides = "collect"),
  width = 8, height = 3.5, dpi = 200)

## Shapley ####
# Only when explore_bogPersistence.R was run with RUN_SHAPLEY <- TRUE.
if (file.exists(file.path(OUT, "shapley_A_population.csv"))) {
long <- function(df, cols_id) {
  df |>
    pivot_longer(any_of(GROUP_ORDER), names_to = "pgroup", values_to = "phi") |>
    mutate(pgroup = factor(pgroup, levels = rev(GROUP_ORDER)))
}
A <- read_csv(file.path(OUT, "shapley_A_population.csv"), show_col_types = FALSE) |>
  filter(group != "otherpeat") |> long()
B <- read_csv(file.path(OUT, "shapley_B_paired.csv"), show_col_types = FALSE) |> long()
C <- read_csv(file.path(OUT, "shapley_C_change.csv"), show_col_types = FALSE) |>
  filter(group != "otherpeat") |> long() |> filter(!pgroup %in% c("terrain", "paleo"))
pA <- ggplot(A, aes(phi, pgroup, fill = group)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = GCOL) +
  labs(title = "A  P(bog) SSP1-2.6 vs common baseline", x = "Shapley value", y = NULL, fill = NULL) +
  theme_bw(9)
pB <- ggplot(B, aes(phi, pgroup)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, fill = GCOL[["persist"]], alpha = 0.5) +
  labs(title = "B  persisting vs nearest lost polygon", x = "Shapley value", y = NULL) +
  theme_bw(9)
pC <- ggplot(C, aes(phi, pgroup, fill = group)) +
  geom_vline(xintercept = 0, colour = "grey60") +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3) +
  scale_fill_manual(values = GCOL) +
  labs(title = "C  change in P(bog), current to SSP1-2.6", x = "Shapley value", y = NULL, fill = NULL) +
  theme_bw(9)
ggsave(file.path(OUT, "shapley.png"), pA / pB / pC + plot_layout(guides = "collect"),
  width = 6, height = 9, dpi = 200)
}

# sessionInfo ####
sessionInfo()
