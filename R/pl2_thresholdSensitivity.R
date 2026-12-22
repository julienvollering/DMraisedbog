#' ---
#' title: "Does projected loss survive a recall-first cutoff?"
#' output: html_document
#' ---

# Robustness check (plan_skillRevision.md E22). The headline maps label each cell with the
# class of highest score (argmax). Recall of raised bog cannot be tested beyond the warmest
# training raised bog, so part of the projected loss could be the forest withholding the
# label. Here the raised-bog label is given whenever the raised-bog SCORE reaches a cutoff,
# swept from strict to lenient, with the SAME cutoff today and in the future, and the share
# of today's raised-bog cells (and of the mapped polygons) that keep the label is recorded.
#
# The scores are vote fractions of a balanced forest, not probabilities: their scale means
# nothing by itself. So each cutoff is expressed by the recall (and FPR) it gives the
# PRODUCTION model on its own out-of-bag scores of its training rows: inside the training
# range, on the scale the projection uses. OOB rows are spatially autocorrelated with
# in-bag rows, so this recall is optimistic as a skill estimate; it only places the cutoffs
# on a readable axis.
#
# Nothing is refitted and no headline number changes.

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(terra)
library(ggplot2)

source("R/functions.R")
source("R/config.R")

## Configuration ####

CUTOFFS <- seq(0.01, 0.95, by = 0.01)
# Recall targets reported in the summary and marked on the figure.
RECALL_TARGETS <- c(0.90, 0.95, 0.99)
HARSH <- FUTURE_SCENARIO
MILD <- MILD_SCENARIO
AXIS <- PARTITION_AXIS

record_settings(
  "R/pl2_thresholdSensitivity.R",
  cutoffs = range(CUTOFFS),
  recall_targets = RECALL_TARGETS,
  cutoff_scale = "production model OOB recall / FPR on its training rows",
  label_rule = "raised bog if bog score >= cutoff, same cutoff today and in the future"
)

## Inputs ####

pred_path <- c(
  "output/pl2/rf_local_pred_brf.tif",
  paste0("output/pl2/rf_local_pred_brf", scenario_suffix(MILD), ".tif")
)
# The projections and the model come from the same pl2_predict.R run, which writes the
# rasters before saving the model, so the model file is always the newer one.
assert_fresher("output/pl2/scenario_comparison_polygons.csv", pred_path[2])

ep <- readRDS("output/pl2/error_profiles.rds")
edge <- ep$axis_ref_production_all[["edge"]]

## The cutoff scale: production OOB recall and FPR ####

model <- readRDS("output/pl2/model_production_brf.rds")
oob_scores <- model$predicted.oob[, RESPONSE_LEVELS]
oob <- tibble(
  score = oob_scores[, "bog"],
  is_bog = model$yvar == "bog",
  argmax = RESPONSE_LEVELS[max.col(oob_scores, ties.method = "first")]
) |>
  filter(!is.na(score))
rm(model, oob_scores)

scale_tbl <- tibble(cutoff = CUTOFFS) |>
  mutate(
    recall_oob = map_dbl(cutoff, ~ mean(oob$score[oob$is_bog] >= .x)),
    fpr_oob = map_dbl(cutoff, ~ mean(oob$score[!oob$is_bog] >= .x))
  )
argmax_oob <- c(
  recall_oob = mean(oob$argmax[oob$is_bog] == "bog"),
  fpr_oob = mean(oob$argmax[!oob$is_bog] == "bog")
)
cat("Argmax on production OOB: recall", round(argmax_oob[["recall_oob"]], 3),
    "| FPR", round(argmax_oob[["fpr_oob"]], 3), "\n")

## Cells and polygons ####

pred <- c(rast(pred_path[1]), rast(pred_path[2]))
P <- values(pred)
ok <- complete.cases(P)
P <- P[ok, , drop = FALSE]
cell_km2 <- prod(res(pred)) / 1e6
prefix <- c(current = "current_", harsh = "future_", mild = paste0("future", scenario_suffix(MILD), "_"))
score <- map(prefix, ~ P[, paste0(.x, "bog")])
argmax <- map(prefix, function(p) {
  RESPONSE_LEVELS[max.col(P[, paste0(p, RESPONSE_LEVELS)], ties.method = "first")]
})
rm(P)
bio10_harsh <- values(rast("output/pl2/scenario_future.tif")[[AXIS]])[ok]
beyond_harsh <- bio10_harsh > edge
stopifnot(length(beyond_harsh) == length(score$current), !anyNA(beyond_harsh))

polys <- read_csv("output/pl2/scenario_comparison_polygons.csv", show_col_types = FALSE)

# Share of today's labelled cells that keep the label under each scenario; under SSP3-7.0
# split by whether the cell's future bio10 is beyond the warmest training raised bog.
keep_share <- function(now, mild, harsh) {
  tibble(
    cells_today = sum(now),
    km2_today = sum(now) * cell_km2,
    persist_mild = mean(mild[now]),
    persist_harsh = mean(harsh[now]),
    share_beyond_harsh = mean(beyond_harsh[now]),
    persist_harsh_inside = mean(harsh[now & !beyond_harsh]),
    persist_harsh_beyond = mean(harsh[now & beyond_harsh])
  )
}

sweep <- map_dfr(CUTOFFS, function(t) {
  keep_share(score$current >= t, score$mild >= t, score$harsh >= t) |>
    mutate(
      cutoff = t,
      poly_today = mean(polys$pbog_current >= t),
      poly_mild = mean(polys$pbog_mild >= t),
      poly_harsh = mean(polys$pbog_harsh >= t)
    )
}) |>
  left_join(scale_tbl, by = "cutoff")

reference <- keep_share(argmax$current == "bog", argmax$mild == "bog", argmax$harsh == "bog") |>
  mutate(
    rule = "argmax (headline)",
    cutoff = NA_real_,
    poly_today = mean(polys$class_current == "bog"),
    poly_mild = mean(polys$class_mild == "bog"),
    poly_harsh = mean(polys$class_harsh == "bog"),
    recall_oob = argmax_oob[["recall_oob"]],
    fpr_oob = argmax_oob[["fpr_oob"]]
  )

# The cutoffs that reach each recall target on the production OOB scores (the highest
# cutoff that still reaches it).
at_targets <- map_dfr(RECALL_TARGETS, function(r) {
  sweep |>
    filter(recall_oob >= r) |>
    slice_max(cutoff, n = 1) |>
    mutate(rule = sprintf("cutoff at OOB recall >= %.2f", r))
})
summary_tbl <- bind_rows(reference, at_targets) |>
  select(rule, cutoff, recall_oob, fpr_oob, km2_today, persist_mild, persist_harsh,
         share_beyond_harsh, persist_harsh_inside, persist_harsh_beyond,
         poly_today, poly_mild, poly_harsh)
cat("\nPersistence of today's raised-bog cells / polygons, by labelling rule:\n")
print(as.data.frame(summary_tbl), row.names = FALSE, digits = 3)

## Where the lost cells go ####

# Among today's raised-bog cells that lose the label under a scenario, the class of
# highest score among the other two in the future: still peatland (other peat) or not.
lost_to <- map_dfr(seq_len(nrow(summary_tbl)), function(i) {
  t <- summary_tbl$cutoff[i]
  now <- if (is.na(t)) argmax$current == "bog" else score$current >= t
  map_dfr(c(mild = "mild", harsh = "harsh"), function(s) {
    kept <- if (is.na(t)) argmax[[s]] == "bog" else score[[s]] >= t
    lost <- now & !kept
    other <- ifelse(
      values(pred[[paste0(prefix[[s]], "otherpeat")]])[ok][lost] >=
        values(pred[[paste0(prefix[[s]], "nonpeat")]])[ok][lost],
      "otherpeat", "nonpeat"
    )
    tibble(rule = summary_tbl$rule[i], scenario = s, cells_lost = sum(lost),
           share_to_otherpeat = mean(other == "otherpeat"))
  })
})
cat("\nWhere today's raised-bog cells go when they lose the label:\n")
print(as.data.frame(lost_to), row.names = FALSE, digits = 3)

## Save ####

write_csv(sweep, "output/pl2/threshold_sensitivity_sweep.csv", append = FALSE)
write_csv(summary_tbl, "output/pl2/threshold_sensitivity_summary.csv", append = FALSE)
write_csv(lost_to, "output/pl2/threshold_sensitivity_lost_to.csv", append = FALSE)

## Figure ####

# The x-axis is what a lower cutoff COSTS: the production model's out-of-bag FPR (the
# OOB recall is already ~0.95 under argmax, so recall barely separates the cutoffs). The
# right panel shows how far today's raised-bog map grows at the same cutoff, as a multiple
# of the headline (argmax) area.
lab_unit <- c(
  cells = "today's raised-bog cells:\nshare keeping the label",
  poly = "mapped raised-bog polygons:\nshare called raised bog",
  area = "today's raised-bog area,\nmultiple of the headline map"
)
long <- bind_rows(
  sweep |> transmute(fpr_oob, cutoff, unit = "cells", `SSP1-2.6` = persist_mild, `SSP3-7.0` = persist_harsh),
  sweep |> transmute(fpr_oob, cutoff, unit = "poly", `SSP1-2.6` = poly_mild, `SSP3-7.0` = poly_harsh),
  sweep |> transmute(fpr_oob, cutoff, unit = "area", today = km2_today / reference$km2_today)
) |>
  pivot_longer(c(`SSP1-2.6`, `SSP3-7.0`, today), names_to = "scenario", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(unit = factor(lab_unit[unit], levels = lab_unit))
ref_long <- bind_rows(
  reference |> transmute(fpr_oob, unit = "cells", `SSP1-2.6` = persist_mild, `SSP3-7.0` = persist_harsh),
  reference |> transmute(fpr_oob, unit = "poly", `SSP1-2.6` = poly_mild, `SSP3-7.0` = poly_harsh),
  reference |> transmute(fpr_oob, unit = "area", today = 1)
) |>
  pivot_longer(c(`SSP1-2.6`, `SSP3-7.0`, today), names_to = "scenario", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(unit = factor(lab_unit[unit], levels = lab_unit))
g <- ggplot(long, aes(fpr_oob, value, colour = scenario)) +
  geom_line(linewidth = 0.8) +
  geom_point(data = ref_long, size = 2.5, shape = 21, fill = "white", stroke = 1) +
  facet_wrap(~unit, scales = "free_y") +
  scale_colour_manual(values = c("SSP1-2.6" = "#e39a3b", "SSP3-7.0" = "#c1462c", today = "#4a6fa5"), name = NULL) +
  labs(
    x = "false-positive rate of the cutoff on the production model's out-of-bag scores",
    y = NULL,
    caption = "Open circle: argmax labels (headline). Same cutoff today and in the future; cutoffs 0.95 (left) to 0.01 (right)."
  ) +
  theme_minimal(base_size = 10) +
  theme(legend.position = "bottom")
ggsave("output/pl2/threshold_sensitivity.png", g, width = 9, height = 3.8, dpi = 150)
g

# sessionInfo ####

sessionInfo()
