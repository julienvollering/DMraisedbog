# Exploratory (2026-12-22, plan_skillRevision.md E19): can skill be modelled as a function of
# both the offset beyond the forest's warmest training bog and absolute bio10, so every map
# cell is read the same way? Not identified: see output/pl2/gam_identification_check.png.
# Not part of the pipeline. Run from the repository root.

suppressMessages({library(dplyr); library(readr); library(tidyr); library(mgcv); library(ggplot2); library(patchwork)})
source("R/config.R"); source("R/functions.R")
ep <- readRDS("output/pl2/error_profiles.rds")
fr <- read_csv("output/pl2/modeling_frame_regional_partitioned_topfeature.csv",
               col_select = c("scenario", "response", "dataset", "x", "y", "bio10"), show_col_types = FALSE) |>
  filter(scenario == "current") |> select(-scenario)
p <- read_csv("output/pl2/predictions_cv_topfeature.csv", show_col_types = FALSE) |>
  mutate(model = paste(arm, train_partition, sep = ":")) |>
  filter(arm == "truncation" | model %in% ep$inside_models) |>
  left_join(fr, by = c("dataset", "x", "y", "response")) |>
  left_join(ep$model_ref |> select(model, ref_edge), by = "model") |>
  mutate(off_e = bio10 - ref_edge, is_bog = response == "bog", called = pred_class == "bog")
prod_edge <- ep$axis_ref_production_all[["edge"]]
grid <- tibble(bio10 = seq(14.9, 21, by = 0.05), off_e = bio10 - prod_edge)
line <- function(fit, metric) {
  pr <- predict(fit, grid, se.fit = TRUE); inv <- fit$family$linkinv
  grid |> mutate(metric = metric, est = inv(pr$fit), lo = inv(pr$fit - 2 * pr$se.fit), hi = inv(pr$fit + 2 * pr$se.fit))
}
f <- called ~ s(off_e, k = 5) + s(bio10, k = 5)
fr_rec <- bam(f, family = binomial, data = filter(p, is_bog), discrete = TRUE)
fr_fpr <- bam(f, family = binomial, data = filter(p, !is_bog), discrete = TRUE)
cat("no forest effect, concurvity worst:\n"); print(round(concurvity(fr_rec)["worst", ], 2)); print(round(concurvity(fr_fpr)["worst", ], 2))
L <- bind_rows(line(fr_rec, "recall"), line(fr_fpr, "false-positive rate"))
L |> filter(abs(off_e * 2 - round(off_e * 2)) < 0.05) |> select(metric, off_e, est, lo, hi) |>
  mutate(across(where(is.double), ~ round(.x, 2))) |> as.data.frame() |> print()

# Observed per-forest skill in 0.25 C bins, by forest edge.
p$abin <- floor(p$bio10 / 0.25)
mb <- skill_by_model(p, model = "model", by = "abin") |>
  left_join(p |> group_by(model, abin) |> summarise(bio10 = median(bio10), edge = first(ref_edge), .groups = "drop"),
            by = c("model", "abin"))
obs <- bind_rows(
  mb |> filter(n_pos >= 30) |> transmute(model, edge, bio10, metric = "recall", est = recall_bog),
  mb |> filter(n_neg >= 30) |> transmute(model, edge, bio10, metric = "false-positive rate", est = fpr_bog)
)
cov <- p |> mutate(b = round(bio10 / 0.1) * 0.1) |> distinct(model, ref_edge, b)
pa <- ggplot(cov, aes(b, ref_edge)) +
  geom_point(aes(colour = grepl("truncation", model)), size = 1.2, shape = 15) +
  geom_abline(intercept = 0, slope = 1, linetype = 3) +
  annotate("segment", x = 14.9, xend = 21.2, y = prod_edge, yend = prod_edge, colour = "black", linewidth = 1) +
  annotate("text", x = 19.6, y = prod_edge + 0.12, label = "production model (every map cell lies on this line)", size = 3) +
  annotate("text", x = 20.3, y = 16.0, label = "held-out rows beyond\nthe forest's edge", size = 3, colour = "#8c2d04") +
  scale_colour_manual(values = c(`TRUE` = "#8c2d04", `FALSE` = "grey40"), labels = c(`TRUE` = "truncation", `FALSE` = "LOPO, interior"), name = NULL) +
  labs(x = "bio10 of the held-out row (°C)", y = "warmest training raised bog\nof the forest (°C)", title = "A  Where the held-out rows sit") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
pb <- ggplot() +
  geom_ribbon(data = L, aes(bio10, ymin = lo, ymax = hi), fill = "grey80") +
  geom_line(data = L, aes(bio10, est)) +
  geom_point(data = obs, aes(bio10, est, colour = edge), size = 1.6) +
  geom_vline(xintercept = prod_edge, linetype = 2) +
  facet_wrap(~ metric) + scale_colour_viridis_c(name = "forest's edge (°C)") +
  labs(x = "bio10 (°C)", y = NULL, title = "B  Observed per-forest skill (points) and GAM s(offset) + s(bio10) on the production line") +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave("output/pl2/gam_identification_check.png", pa / pb + plot_layout(heights = c(1, 1.2)), width = 9, height = 8, dpi = 150)
cat("wrote output/pl2/gam_identification_check.png\n")

# sessionInfo ####
sessionInfo()
