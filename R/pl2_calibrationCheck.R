# How generous is the bog map, and what counts as "no longer suitable"? ####

# PURPOSE: Reads the production projection against the Lyngstad survey footprint, where raised bog is mapped completely, to say how far the predicted class over-calls raised bog, and applies a lenient and a strict criterion for loss under each scenario.

# REPORTED IN: Methods, "Projection"; Results, "Projected change at the mapped raised bogs"
# (predicted against mapped area) and "A milder scenario"; S8 Table. History:
# plan_calibration_check.md. An earlier version also computed prior-shifted (calibrated)
# probabilities and a criterion on them; not reported, removed 2026-12-22 (git has it).

# The production forest is trained at equal class priors (make.wt / make.size), so argmax
# answers "which class is most likely at equal priors" and over-predicts bog against real
# prevalence. Two things are measured from rasters that already exist (no new prediction):
#
#  A. Commission. How many cells the present-day map calls bog inside the footprint, against
#     how many are mapped bog.
#  B. Loss criteria. Class flip (lenient), falling below a percentile of the raised-bog score
#     at present-day mapped bogs (strict), and a sweep of other cuts, per scenario.
#
# IN-SAMPLE CAVEAT. Every Norwegian bog cell, and a subsample of the footprint's absence
# cells, is a training row of the production forest, so the projected probability there is
# in-sample and flatters recall. At those cells the OOB probability from the reference fit
# (below) is substituted for the current-climate value. Future values are always the projection: no
# training row carries future climate.
#
# REFERENCE FIT. The production forest draws 3 x n_bog rows per tree without replacement
# at equal class weight, so each tree takes ~98% of the bog rows and a bog row is OOB in
# only ~1.5% of its 1,000 trees. OOB P(bog) at the mapped bogs then rests on a handful of
# trees, and the 10th percentile used as the strict loss cut is coarse (0.556 = 5/9 on
# 2026-10-07). The OOB values here come instead from a sidecar fit: the same call as
# pl2_predict.R (same frame, same make.wt / make.size / swor recipe) with many more trees,
# so it is the same estimator with the Monte-Carlo noise taken out. It is used only for
# OOB values at training cells; the projection is still the production forest's.

library(readr)
library(dplyr)
library(tidyr)
library(purrr)
library(sf)
library(terra)
library(randomForestSRC)

source("R/functions.R")
source("R/config.R")

# Band edges for artype_60 -- must match pl0_labelNorwayBlock.R, which defines what
# "otherpeat" and "nonpeat" mean in the Norway block. Cells in between were excluded from
# training ("mixed"); cells without artype_60 are "unlabelled".
OTHERPEAT_MIN <- 0.5
NONPEAT_MAX <- 0.1

# Reference percentile of balanced P(bog) at present-day mapped bogs below which a cell
# counts as lost (the strict criterion).
REF_PERCENTILE <- 0.10

# Cuts on balanced P(bog) for the persistence sweep in step B: how the share of present
# bog that stays suitable depends on where the strict cut is put. Extended down to 0.01 on
# 2026-12-22: does the loss survive a lenient, recall-first cut?
PERSIST_CUTS <- c(0.01, 0.02, 0.05, seq(0.10, 0.70, by = 0.05))

# Sidecar reference fit (see REFERENCE FIT above). At ~1.5% OOB per bog row, 13,000 trees
# leave each bog row OOB in ~200. The diagnostic fit counts the actual OOB rate from the
# in-bag record, which the production fit did not keep.
REF_NTREE <- 13000
REF_SEED <- -4242
DIAG_NTREE <- 200

record_settings(
  "R/pl2_calibrationCheck.R",
  otherpeat_min_artype60 = OTHERPEAT_MIN,
  nonpeat_max_artype60 = NONPEAT_MAX,
  ref_percentile = REF_PERCENTILE,
  persistence_cuts = PERSIST_CUTS,
  current_probabilities = "OOB of the sidecar reference fit at Norwegian training cells, production projection elsewhere",
  reference_ntree = REF_NTREE,
  reference_seed = REF_SEED,
  diagnostic_ntree = DIAG_NTREE
)

## Load predictions ####

SCEN <- tibble(
  scenario = c("current", FUTURE_SCENARIO, MILD_SCENARIO),
  prefix = c(
    "current_", "future_", paste0("future", scenario_suffix(MILD_SCENARIO), "_")
  )
)

pred <- c(
  rast("output/pl2/rf_local_pred_brf.tif"),
  rast(paste0("output/pl2/rf_local_pred_brf", scenario_suffix(MILD_SCENARIO), ".tif"))
)
stopifnot(all(unlist(map(SCEN$prefix, ~ paste0(.x, RESPONSE_LEVELS))) %in% names(pred)))
cell_km2 <- prod(res(pred)) / 1e6

# Full-domain probabilities, one matrix per scenario, rows = cells with a prediction.
P_all <- values(pred)
ok <- which(complete.cases(P_all))
P_all <- P_all[ok, , drop = FALSE]
scen_mat <- function(M, prefix) {
  out <- M[, paste0(prefix, RESPONSE_LEVELS), drop = FALSE]
  colnames(out) <- RESPONSE_LEVELS
  out
}
P <- set_names(map(SCEN$prefix, ~ scen_mat(P_all, .x)), SCEN$scenario)
rm(P_all)
row_of_cell <- rep(NA_integer_, ncell(pred))
row_of_cell[ok] <- seq_along(ok)

argmax <- function(M) {
  factor(RESPONSE_LEVELS[max.col(M, ties.method = "first")], levels = RESPONSE_LEVELS)
}

## OOB substitution at the Norwegian training cells ####

mf <- read_csv("output/pl2/modeling_frame_regional.csv", show_col_types = FALSE) |>
  filter(scenario == "current")
model <- readRDS("output/pl2/model_production_brf.rds")
oob_prod <- model$predicted.oob[, RESPONSE_LEVELS]
prod_xvars <- model$xvar.names
# pl2_predict.R fits on the current rows of the frame in file order, so OOB rows line up.
stopifnot(
  nrow(oob_prod) == nrow(mf),
  identical(as.character(model$yvar), mf$response)
)
rm(model)
gc()

# The training frame exactly as pl2_predict.R builds it.
train_df <- mf |>
  select(-scenario, -x, -y) |>
  mutate(response = factor(response, levels = RESPONSE_LEVELS)) |>
  as.data.frame()
predictor_names <- setdiff(names(train_df), c("response", "dataset"))
train_df <- train_df[, c("response", predictor_names)]
stopifnot(setequal(predictor_names, prod_xvars))

fit_reference <- function(ntree, seed, membership = FALSE) {
  rfsrc(
    formula = response ~ .,
    data = train_df,
    ntree = ntree,
    case.wt = randomForestSRC:::make.wt(train_df$response),
    sampsize = randomForestSRC:::make.size(train_df$response),
    importance = FALSE,
    forest = FALSE,
    membership = membership,
    seed = seed
  )
}

# Diagnostic: share of trees in which a row is OOB, by class, from the in-bag record.
diag_fit <- fit_reference(DIAG_NTREE, REF_SEED - 1, membership = TRUE)
oob_rate <- rowMeans(diag_fit$inbag == 0)
rm(diag_fit)
gc()

t_ref <- Sys.time()
ref_fit <- fit_reference(REF_NTREE, REF_SEED)
cat(
  "Reference fit,", REF_NTREE, "trees:",
  round(as.numeric(difftime(Sys.time(), t_ref, units = "mins")), 1), "min\n"
)
oob <- ref_fit$predicted.oob[, RESPONSE_LEVELS]
rm(ref_fit)
gc()
stopifnot(nrow(oob) == nrow(mf), !anyNA(oob))

oob_trees <- tibble(response = train_df$response, oob_rate = oob_rate) |>
  group_by(response) |>
  summarise(
    n_rows = n(),
    oob_rate_mean = mean(oob_rate),
    oob_rate_min = min(oob_rate),
    oob_trees_production = oob_rate_mean * 1000,
    oob_trees_reference = oob_rate_mean * REF_NTREE,
    .groups = "drop"
  )
cat("\nShare of trees in which a training row is OOB (diagnostic fit):\n")
print(as.data.frame(oob_trees), row.names = FALSE, digits = 3)

no_rows <- which(mf$dataset == "NO")
train_cell <- cellFromXY(pred, as.matrix(mf[no_rows, c("x", "y")]))
stopifnot(
  !anyNA(train_cell),
  !anyDuplicated(train_cell),
  max(abs(xyFromCell(pred, train_cell) - as.matrix(mf[no_rows, c("x", "y")]))) < 1e-6
)
train_row <- row_of_cell[train_cell]
stopifnot(!anyNA(train_row))

P_cur_oob <- P[["current"]]
P_cur_oob[train_row, ] <- oob[no_rows, ]
cat("OOB probabilities substituted at", length(train_row), "Norwegian training cells\n")

## Footprint population and mapped class ####

# The footprint is the presence + absence population of pl0_rasterizePresenceAbsence.R:
# presence = cells whose centre falls in a Lyngstad raised-bog polygon, absence = the rest
# of the NiB survey footprint (cells whose centre falls in it). A cell partly covered by a
# bog polygon whose centre is outside counts as absence -- see the comment there.
presence <- read_csv("output/presence_coords_regional.csv", show_col_types = FALSE)
absence <- read_csv("output/absence_coords_regional.csv", show_col_types = FALSE)
fp_xy <- bind_rows(
  presence |> mutate(mapped_bog = TRUE),
  absence |> mutate(mapped_bog = FALSE)
)
fp_cell <- cellFromXY(pred, as.matrix(fp_xy[c("x", "y")]))
stopifnot(!anyNA(fp_cell), !anyDuplicated(fp_cell))

preds_reg <- rast("output/predictors_regional_250m_Norway_current_EPSG3035.tif")
artype <- terra::extract(preds_reg[["artype_60"]], as.matrix(fp_xy[c("x", "y")]))[[1]]

fp <- fp_xy |>
  mutate(
    cell = fp_cell,
    row = row_of_cell[fp_cell],
    artype_60 = artype,
    mapped = factor(
      case_when(
        mapped_bog ~ "bog",
        is.na(artype_60) ~ "unlabelled",
        artype_60 >= OTHERPEAT_MIN ~ "otherpeat",
        artype_60 < NONPEAT_MAX ~ "nonpeat",
        TRUE ~ "mixed"
      ),
      levels = c(RESPONSE_LEVELS, "mixed", "unlabelled")
    )
  )
# The projection domain is the land-use / water screen the training rows passed (applied
# to the scenario stacks in pl2_createModelingFrame.R), so footprint cells
# the screen drops have no prediction and leave here. The footprint population is
# therefore the screened footprint.
cat(
  "Footprint cells:", nrow(fp), "| without a prediction:", sum(is.na(fp$row)),
  "(mapped bog:", sum(is.na(fp$row) & fp$mapped == "bog"), ")\n"
)
fp <- fp |> filter(!is.na(row))
stopifnot(
  "footprint cells with a prediction fail the land-use screen" =
    all(landuse_screen_keep(fp, label = "footprint"))
)

cat("\nFootprint cells by mapped class:\n")
print(as.data.frame(count(fp, mapped)), row.names = FALSE)

## A. Commission inside the footprint ####

pbog_fp <- P_cur_oob[fp$row, "bog"]
cls_fp <- argmax(P_cur_oob[fp$row, , drop = FALSE])

score <- function(called, mapped) {
  tp <- sum(called & mapped == "bog")
  n_called <- sum(called)
  n_mapped <- sum(mapped == "bog")
  tibble(
    n_cells = length(mapped),
    n_mapped_bog = n_mapped,
    prevalence = n_mapped / length(mapped),
    n_pred_bog = n_called,
    tp = tp,
    recall = tp / n_mapped,
    precision = tp / n_called,
    commission = 1 - tp / n_called,
    pred_to_mapped_ratio = n_called / n_mapped,
    on_otherpeat = sum(called & mapped == "otherpeat"),
    on_nonpeat = sum(called & mapped == "nonpeat"),
    on_mixed = sum(called & mapped == "mixed"),
    on_unlabelled = sum(called & mapped == "unlabelled")
  )
}

# The split of the called cells by what they are mapped as (on_*) is NOT REPORTED: it shows
# that most of the over-call falls on land of the other two classes, not on mixed cells.
commission <- score(cls_fp == "bog", fp$mapped) |>
  mutate(population = "footprint", probabilities = "oob", rule = "argmax", .before = 1)

cat("\nA. Present-day bog calls inside the footprint:\n")
print(as.data.frame(commission), row.names = FALSE, digits = 3)
write_csv(commission, "output/pl2/calibration_footprint.csv", append = FALSE)

## B. Loss criteria at present-day bog ####

# Reference: balanced P(bog), OOB, at present-day mapped bog cells in the footprint.
at_mapped <- fp$mapped == "bog"
ref_pbal <- pbog_fp[at_mapped]
ref_p <- unname(quantile(ref_pbal, REF_PERCENTILE))
cat("\nB. Reference cut at mapped bog (OOB):", signif(ref_p, 4), "\n")

# The same reference from the production forest's own OOB (~15 trees per bog row). NOT
# REPORTED as a value: it is the evidence for S8 Table's statement that the production OOB
# scores rest on too few trees for a stable percentile. Built like P_cur_oob: OOB
# at training cells, projection at the mapped-bog cells that are not training rows.
P_cur_oob_prod <- P[["current"]]
P_cur_oob_prod[train_row, ] <- oob_prod[no_rows, ]
ref_pbal_prod <- P_cur_oob_prod[fp$row[at_mapped], "bog"]
rm(P_cur_oob_prod)
cat(
  "Mapped bog cells in the footprint that are training rows:",
  sum(fp$cell[at_mapped] %in% train_cell), "of", sum(at_mapped), "\n"
)
ref_q <- c(0, 0.05, REF_PERCENTILE, 0.25, 0.5)
bog_oob_rate <- oob_trees$oob_rate_mean[oob_trees$response == "bog"]
ref_row <- function(source, ntree, pbog) {
  tibble(
    source = source,
    ntree = ntree,
    n_mapped_bog = length(pbog),
    oob_trees_per_bog_row = bog_oob_rate * ntree,
    !!!set_names(as.list(quantile(pbog, ref_q, names = FALSE)), paste0("q", ref_q * 100)),
    share_at_1 = mean(pbog == 1)
  )
}
reference_tbl <- bind_rows(
  ref_row("reference fit", REF_NTREE, ref_pbal),
  ref_row("production fit", 1000, ref_pbal_prod)
)
cat("\nOOB balanced P(bog) at mapped bogs, reference vs production fit:\n")
print(as.data.frame(reference_tbl), row.names = FALSE, digits = 3)
write_csv(oob_trees, "output/pl2/calibration_oob_trees.csv", append = FALSE)
write_csv(reference_tbl, "output/pl2/calibration_reference.csv", append = FALSE)

# Criteria, each a function of a probability matrix (rows = cells).
criteria <- list(
  "class flip (argmax bog)" = function(M) argmax(M) == "bog",
  "balanced P(bog) >= reference P10" = function(M) M[, "bog"] >= ref_p
)

# Two populations of present-day bog:
#  - mapped bog in the footprint: current values are OOB (the reference cells themselves);
#  - argmax bog over Norway today: defined on the projection, as in
#    pl2_compareScenarios.R, so the class-flip rows reproduce its persistence table.
pop_rows <- list(
  "mapped bog (footprint)" = fp$row[at_mapped],
  "argmax bog today (Norway)" = which(argmax(P[["current"]]) == "bog")
)
values_for <- function(pop, s, rows) {
  if (s == "current" && pop == "mapped bog (footprint)") {
    P_cur_oob[rows, , drop = FALSE]
  } else {
    P[[s]][rows, , drop = FALSE]
  }
}

flags <- list()
criteria_tbl <- expand_grid(population = names(pop_rows), scenario = SCEN$scenario) |>
  pmap_dfr(function(population, scenario) {
    rows <- pop_rows[[population]]
    M <- values_for(population, scenario, rows)
    f <- map(criteria, ~ .x(M))
    flags[[paste(population, scenario, sep = "|")]] <<- f
    tibble(
      population = population,
      scenario = scenario,
      criterion = names(criteria),
      threshold = c(NA, ref_p),
      n_population = length(rows),
      cells_suitable = map_int(f, sum),
      km2_suitable = cells_suitable * cell_km2,
      pct_suitable = 100 * cells_suitable / length(rows)
    )
  })

cat("\nPresent-day bog that stays suitable, by criterion:\n")
criteria_tbl |>
  select(population, scenario, criterion, cells_suitable, km2_suitable, pct_suitable) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 4)
write_csv(criteria_tbl, "output/pl2/scenario_comparison_criteria.csv", append = FALSE)

# Consistency with pl2_compareScenarios.R: the class-flip rows for the argmax population
# must reproduce its persistence table.
persist_old <- read_csv(
  "output/pl2/scenario_comparison_persistence_cells.csv", show_col_types = FALSE
)
for (s in c(MILD_SCENARIO, FUTURE_SCENARIO)) {
  old <- persist_old |>
    filter(persist %in% c("bog under both", paste("bog under", s, "only"))) |>
    pull(cells) |>
    sum()
  new <- criteria_tbl |>
    filter(population == "argmax bog today (Norway)", scenario == s,
           criterion == "class flip (argmax bog)") |>
    pull(cells_suitable)
  cat("Class-flip persistence,", s, ": here", new, "| pl2_compareScenarios.R", old, "\n")
}

# Where the two criteria disagree: present-day bog cells by which of them still call the cell
# suitable. ms/_setup.R checks on this table that the strict criterion keeps a subset of the
# cells the class keeps, as Methods say.
short <- c(
  "class flip (argmax bog)" = "flip",
  "balanced P(bog) >= reference P10" = "p10"
)
agreement <- expand_grid(
  population = names(pop_rows), scenario = c(MILD_SCENARIO, FUTURE_SCENARIO)
) |>
  pmap_dfr(function(population, scenario) {
    f <- flags[[paste(population, scenario, sep = "|")]][names(short)]
    as_tibble(set_names(f, short)) |>
      count(flip, p10, name = "cells") |>
      mutate(population = population, scenario = scenario, km2 = cells * cell_km2,
             .before = 1)
  })
cat("\nAgreement between criteria (TRUE = still suitable):\n")
print(as.data.frame(agreement), row.names = FALSE, digits = 4)
write_csv(agreement, "output/pl2/scenario_comparison_criteria_agreement.csv", append = FALSE)

# Persistence against the cut. Under SSP1-2.6 the share of present bog kept falls steeply
# between cuts of 0.4 and 0.5 (notebook 2026-11-19), so the strict bound is quoted with
# the sweep, not on the reference P10 alone.
sweep_tbl <- expand_grid(population = names(pop_rows), scenario = SCEN$scenario) |>
  pmap_dfr(function(population, scenario) {
    rows <- pop_rows[[population]]
    pb <- values_for(population, scenario, rows)[, "bog"]
    tibble(
      population = population,
      scenario = scenario,
      cut = c(PERSIST_CUTS, ref_p),
      is_reference = c(rep(FALSE, length(PERSIST_CUTS)), TRUE),
      n_population = length(rows),
      cells_suitable = map_int(cut, ~ sum(pb >= .x)),
      km2_suitable = cells_suitable * cell_km2,
      pct_suitable = 100 * cells_suitable / length(rows),
      max_pbog = max(pb)
    )
  })
# A third population, defined by the cut itself: cells with P(bog) >= cut today over Norway
# (projection), and the share of them still >= the same cut in each scenario. This is the
# self-consistent reading of a lenient cut (it also widens today's map); the fixed
# populations above hold today's bog constant. Its n_population grows as the cut falls,
# and the absolute area is not a measure of how lenient the cut is: argmax already calls
# 137x the mapped bog area in the footprint (step A).
same_cut_tbl <- map_dfr(PERSIST_CUTS, function(cut) {
  now <- P[["current"]][, "bog"] >= cut
  map_dfr(SCEN$scenario, function(s) {
    kept <- now & P[[s]][, "bog"] >= cut
    tibble(
      population = "P(bog) >= cut today (Norway)",
      scenario = s,
      cut = cut,
      is_reference = FALSE,
      n_population = sum(now),
      cells_suitable = sum(kept),
      km2_suitable = cells_suitable * cell_km2,
      pct_suitable = 100 * cells_suitable / sum(now),
      max_pbog = max(P[[s]][now, "bog"])
    )
  })
})
sweep_tbl <- bind_rows(sweep_tbl, same_cut_tbl)

cat("\nShare of present-day bog with balanced P(bog) >= cut:\n")
sweep_tbl |>
  select(population, scenario, cut, pct_suitable) |>
  mutate(cut = round(cut, 3)) |>
  pivot_wider(names_from = cut, values_from = pct_suitable) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 3)
write_csv(sweep_tbl, "output/pl2/scenario_comparison_criteria_sweep.csv", append = FALSE)

# Where present-day bog goes when it loses the class (class-flip criterion): still
# peatland (other peat) or not (non-peat), by the future argmax. NOT REPORTED: the per-cell
# check behind Results' polygon-level statement that the bogs become non-peat.
lost_to <- expand_grid(
  population = names(pop_rows), scenario = c(MILD_SCENARIO, FUTURE_SCENARIO)
) |>
  pmap_dfr(function(population, scenario) {
    cls <- argmax(values_for(population, scenario, pop_rows[[population]]))
    tibble(
      population = population,
      scenario = scenario,
      cells_lost = sum(cls != "bog"),
      share_to_otherpeat = mean(cls[cls != "bog"] == "otherpeat"),
      share_to_nonpeat = mean(cls[cls != "bog"] == "nonpeat")
    )
  })
cat("\nWhere present-day bog goes when it loses the class:\n")
print(as.data.frame(lost_to), row.names = FALSE, digits = 3)
write_csv(lost_to, "output/pl2/scenario_comparison_lost_to.csv", append = FALSE)

# sessionInfo ####

sessioninfo::session_info()
