# Every number quoted in the prose is read here. Paths are relative to ms/
# (quarto render ms/ms.qmd).
library(readr)
library(dplyr)
library(tidyr)
library(knitr)

OUT <- "../output"
rd <- function(...) read_csv(file.path(...), show_col_types = FALSE)

## GUARD: the pipeline is complete and the manuscript tables are not older than it ####
man <- rd(OUT, "run_manifest.csv")
last_run <- man |>
  arrange(end) |>
  group_by(script) |>
  slice_tail(n = 1) |>
  ungroup()
stopifnot(
  "latest run of a pipeline script failed (output/run_manifest.csv)" = all(
    last_run$status == "ok"
  )
)
produced <- file.path(
  OUT,
  unlist(strsplit(last_run$files[nzchar(last_run$files)], ";"))
)
produced <- produced[file.exists(produced)]
stopifnot(
  "ms/tables is older than the pipeline outputs: rerun ms/make_figures.R" = all(
    file.mtime(list.files("tables", full.names = TRUE)) >=
      max(file.mtime(produced))
  )
)

## Formatting helpers ####
n0 <- function(x) {
  format(round(x), big.mark = ",", trim = TRUE, scientific = FALSE)
}
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)
f2 <- function(x) f1(x, 2)
pc <- function(x, d = 0) paste0(formatC(100 * x, format = "f", digits = d), "%")
sg <- function(x, d = 1) formatC(x, format = "f", digits = d, flag = "+")
fp <- function(x) {
  paste0(formatC(x, format = "f", digits = ifelse(x < 1, 2, 1)), "%")
} # x in percent
fps <- function(x, s = 2) {
  paste0(
    format(signif(x, s), scientific = FALSE, drop0trailing = TRUE, trim = TRUE),
    "%"
  )
} # x in percent, to s significant digits (design-weighted prevalences are ~0.001-0.1%)
cap1 <- function(x) sub("^(.)", "\\U\\1", x, perl = TRUE)

## Tables and CSVs ####
sn <- tibble::deframe(rd("tables", "study_numbers.csv"))
S <- function(k) unname(sn[[k]])
stopifnot(
  "gsp no-data code present in the training or projection frame" = S(
    "gsp_nodata_rows_training"
  ) ==
    0 &&
    S("gsp_nodata_rows_future") == 0
)
settings <- rd(OUT, "pipeline_settings.csv")
stopifnot(
  # GUARD: partitions, draw and skill curves all sit on bio10; the prose says so
  "partition axis is no longer pinned to bio10" = settings |>
    filter(
      script == "R/pl2_partitionDataByTopFeature.R",
      setting == "axis_rule"
    ) |>
    pull(value) ==
    "pinned: bio10",
  "error-profile axis feature is no longer bio10" = settings |>
    filter(script == "R/pl2_fitErrorProfiles.R", setting == "axis_feature") |>
    pull(value) ==
    "bio10"
)

frame <- rd("tables", "tbl_frame.csv")
fr <- function(resp, col = "total") frame[[col]][frame$response == resp]
n_all <- sum(frame$total)

cv <- rd("tables", "tbl_cv.csv")
cvv <- function(arm, slice, col) cv[[col]][cv$arm == arm & cv$slice == slice]

# fig-skill's bins: the mean over forests per 0.25 degC bin of bio10. fb(18, "fpr_bog") is the
# bin starting at 18 degC.
bb <- rd(OUT, "pl2", "error_profiles_bio10_bins.csv") |>
  filter(forests == "main") |>
  mutate(lo = bin_lo, n_bog = n_pos_max)
fb <- function(lo, col) bb[[col]][abs(bb$lo - lo) < 1e-9]
bf <- rd(OUT, "pl2", "error_profiles_bio10_by_forest.csv") |>
  filter(forests == "main")
TRUNC_CUTS <- sort(unique(as.numeric(sub(
  "^truncation:below-", "", grep("^truncation:below-", bf$model, value = TRUE)
))))
warm_recall <- bb$recall_bog[bb$lo >= 17 & bb$lo < 17.75 & !is.na(bb$recall_bog)]
stopifnot(
  # GUARDS: the prose of "Skill along the temperature gradient" and its Methods
  "not five truncation forests or three interior folds" = length(TRUNC_CUTS) == 5 &&
    length(unique(grep("^lopo:", bf$model, value = TRUE))) == 3,
  "the bin width is not 0.25 (the bins are named in the text)" = S("skill_bio10_bin") == 0.25,
  "the false-positive rate no longer peaks at 18.00-18.25 (the prose says so)" =
    bb$lo[which.max(bb$fpr_bog)] == 18,
  "the forests no longer differ widely above 19.25 degC (range of the false-positive rate)" =
    with(bb[bb$lo >= 19.25 & bb$lo < 21, ], mean(fpr_bog_max - fpr_bog_min)) > 0.3,
  "the warm-truncation forests no longer miss most raised bogs between 16 and 17 degC" =
    all(bb$recall_bog[bb$lo >= 16 & bb$lo < 17] < 0.5),
  "fewer than five forests in the peak bin" = fb(18, "n_models_neg") == 5,
  "forests extended beyond their warmest bog call over 10% of absences at 16.75 (prose: rarely)" =
    fb(16.75, "fpr_bog_max") < 0.1,
  "the forests no longer part above 20 degC" = S("fpr_above20_highest_forest") > 0.5 &&
    S("fpr_above20_second_forest") < 0.1,
  "the forest calling most above 20 degC is not the one trained on the coldest range" =
    bf |> filter(bin_lo >= 20, !is.na(fpr_bog)) |> group_by(model) |>
      summarise(f = mean(fpr_bog)) |> slice_max(f) |> pull(model) ==
      sprintf("truncation:below-%.2f", min(TRUNC_CUTS)),
  "recall is not lowest at 16.50-16.75" = bb$lo[which.min(bb$recall_bog)] == 16.5,
  "recall at 17.00-17.75 is not higher again" = min(warm_recall) > 2 * fb(16.5, "recall_bog"),
  "the bins at 17.00-17.75 are no longer thin" = all(bb$bin_thin[bb$lo >= 17 & bb$lo < 17.75]) &&
    max(bb$n_bog[bb$lo >= 17 & bb$lo < 17.75]) == bb$n_bog[bb$lo == 17],
  "the interior folds are not better than all folds" =
    S("lopo_interior_auc_bog") > cvv("lopo", "all", "auc_bog") &&
      S("lopo_interior_recall_bog") > cvv("lopo", "all", "recall_bog"),
  "the interior folds no longer have the higher false-positive rate" =
    S("lopo_interior_fpr_bog") > cvv("lopo", "all", "fpr_bog"),
  "interior forests score cells above 16 degC, or truncation forests below 15.75" =
    max(bf$bio10_median[grepl("^lopo", bf$model)]) < 16 &&
      min(bf$bio10_median[grepl("^trunc", bf$model)]) > 15.9,
  "bio10 is not the best axis for the forests of fig-skill" =
    S("axis_main_fpr_bio10_daic") == 0 && S("axis_warm_side_fpr_bio10_daic") == 0,
  "over all arms the offset no longer does as well as bio10" =
    abs(S("axis_all_fpr_offset_dev") - S("axis_all_fpr_bio10_dev")) < 0.01,
  "half of the mapped bogs are not beyond the peak bin under SSP3-7.0" =
    S("lyngstad_bio10_fut_median") > 18.25,
  "the forests do not call raised bog most liberally at 17.50-18.25 (the prose names the range)" =
    min(bb$fpr_bog[bb$lo >= 17.5 & bb$lo < 18.25]) > max(bb$fpr_bog[bb$lo >= 16.5 & (bb$lo < 17.5 | bb$lo >= 18.25)]),
  "the SSP1-2.6 median is not above 16 degC" = S("lyngstad_bio10_mild_median") > 16
)
rng <- function(x) {
  if (min(x) == max(x)) as.character(min(x)) else paste(min(x), "to", max(x))
}

# Occupancy grid, one row per block x bio10 band x gsp band. prevalence_pct is
# design-weighted (each absence weighted by available / drawn in its block, class and
# stratum), prevalence_sampled_pct is the raw training-frame share. The future share
# depends only on the climate cell, so it is repeated in both blocks' rows.
occ <- rd("tables", "tbl_occupancy.csv")
oc <- function(blk, b, g, col) {
  occ[[col]][occ$block == blk & occ$bio10_band == b & occ$gsp_band == g]
}
WET <- "> 650"
fut_grid <- occ |> distinct(bio10_band, gsp_band, future_bog_pct)
stopifnot(
  "future share differs between the blocks' rows of one climate cell" = !anyDuplicated(
    fut_grid[c("bio10_band", "gsp_band")]
  )
)
fut <- function(b, g) {
  fut_grid$future_bog_pct[fut_grid$bio10_band == b & fut_grid$gsp_band == g] /
    100
}
MID <- "500-650"
# The same cells under SSP1-2.6: the share that moves into the 16-18 degC band
fut_grid_mild <- occ |> distinct(bio10_band, gsp_band, future_bog_pct_ssp126)
fut_mild <- function(b) {
  sum(fut_grid_mild$future_bog_pct_ssp126[fut_grid_mild$bio10_band == b]) / 100
}
fut_mild_16_18 <- fut_mild("16-18")
# Design-weighted prevalence at 16-18 degC over that at 14-16 degC, within one block and band
warm_ratio <- function(blk, g) {
  oc(blk, "16-18", g, "prevalence_pct") / oc(blk, "14-16", g, "prevalence_pct")
}
stopifnot(
  # GUARDS: where SSP1-2.6 takes the raised-bog cells, and what the two blocks show there
  # (Results, Where the future takes...; Projected change; Discussion (i), (ii))
  "SSP1-2.6 moves raised-bog cells above 18 degC (the prose says none)" =
    fut_mild(">18") == 0 && S("future_bog_share_above_pooled_bog_max_mild") == 0,
  "SSP1-2.6 no longer moves most raised-bog cells to 16-18 degC" = fut_mild_16_18 > 0.5,
  "raised bogs are rarer in Europe at 16-18 than at 14-16 degC (the prose says no rarer)" =
    all(vapply(unique(occ$gsp_band), \(g) warm_ratio("Europe", g), numeric(1)) >= 0.99),
  "raised bogs are not rarer in Norway at 16-18 than at 14-16 degC" =
    all(vapply(unique(occ$gsp_band), \(g) warm_ratio("Norway", g), numeric(1)) < 0.9),
  "500-650 mm is not the moisture band that receives the most cells under SSP1-2.6" = local({
    m <- fut_grid_mild[fut_grid_mild$bio10_band == "16-18", ]
    m$gsp_band[which.max(m$future_bog_pct_ssp126)] == MID
  }),
  "most raised-bog cells are not warmer than any Norwegian raised bog today under both scenarios" =
    min(S("future_bog_share_above_no_bog_max_mild"), S("future_bog_share_above_no_bog_max")) > 0.5,
  "growing-season precipitation does not rise at the raised-bog cells under both scenarios" =
    S("no_bog_gsp_median") < S("future_bog_gsp_median_mild") &&
      S("future_bog_gsp_median_mild") < S("future_bog_gsp_median")
)
# Share of the future raised-bog cells that land in grid cells holding at most one
# European raised-bog cell today (the prose: "at most one raised bog").
fut_sparse <- occ |>
  filter(block == "Europe", n_bog <= 1) |>
  pull(future_bog_pct) |>
  sum() /
  100
stopifnot(
  # GUARD: the prose says "none" of the middle-moisture cells above 18 degC is a raised bog
  "EU 500-650 > 18 now holds a raised bog (the prose says none)" = oc(
    "Europe",
    ">18",
    MID,
    "n_bog"
  ) ==
    0
)
# Area of the European domain warmer than 18 degC: candidate cells of the absence draw in
# the 1 degC strata above 18 (both absence classes) plus the raised-bog cells there, at
# 250 m (0.0625 km^2 a cell). The landscape the warm training cells were drawn from.
warm_km2 <- (rd(OUT, "pl0", "eu_absence_allocation.csv") |>
  filter(bio10_from >= 18) |>
  pull(available) |>
  sum() +
  sum(occ$n_bog[occ$block == "Europe" & occ$bio10_band == ">18"])) *
  0.0625
stopifnot(
  # GUARD: within the European block, the wet > 18 degC cell has the lowest weighted
  # prevalence of the wet column outside the cold band (the prose reads a drop into it)
  "EU wet > 18 is no longer below EU wet 16-18 (design-weighted)" = oc(
    "Europe",
    ">18",
    WET,
    "prevalence_pct"
  ) <
    oc("Europe", "16-18", WET, "prevalence_pct")
)

trans <- rd("tables", "tbl_transitions.csv")
shr <- rd("tables", "tbl_domain_class_share.csv")
sh <- function(scn, cls, col = "majority_share") {
  shr[[col]][shr$scenario == scn & shr$class == cls]
}
# Cells predicted raised bog in 2071-2100 (SSP3-7.0), by their predicted class today.
dtr <- rd("tables", "tbl_domain_transitions.csv")
fut_bog <- dtr |> filter(class_future == "bog")
fut_from <- function(cls) {
  fut_bog$n_cells[fut_bog$class_current == cls] / sum(fut_bog$n_cells)
}
stopifnot(
  # GUARD: the prose reports where the future raised-bog cells come from as other
  # peatland and non-peat only, so the share already raised bog today must stay small
  "over 5% of the future raised-bog cells are raised bog today (the prose leaves them out)" = fut_from(
    "bog"
  ) <
    0.05
)
tr_n <- function(cur = NULL, fut = NULL) {
  ok <- rep(TRUE, nrow(trans))
  if (!is.null(cur)) {
    ok <- ok & trans$class_current == cur
  }
  if (!is.null(fut)) {
    ok <- ok & trans$class_future == fut
  }
  sum(trans$n_polygons[ok])
}
# Results, Cross-validated skill: the warmest partition's raised bogs ranked "close to
# chance" by the leave-one-partition-out forest
stopifnot(abs(S("lopo_auc_bog_warmest") - 0.5) < 0.1)
pr <- rd("tables", "tblS_predictors.csv")
# Study system: the training data cover all the projected bio10 of the mapped raised bogs
local({
  p <- rd(OUT, "pl2", "scenario_comparison_polygons.csv")
  stopifnot(
    "the training data no longer cover the projected bio10 of the mapped bogs" =
      max(S("eu_absence_bio10_max"), S("no_train_bio10_max")) > max(p$bio10_harsh, p$bio10_mild)
  )
})
shift <- function(v) pr$projected_shift_sd[pr$predictor == v]
# Study system: of the predictors that change with the scenario, "the six most important
# for raised bog all measure growing-season warmth" and are "nearly interchangeable";
# bio10 "shifts by almost one standard deviation under SSP3-7.0"
local({
  d <- pr[pr$changes_under_scenario == "yes", ]
  top6 <- d$predictor[order(-d$importance_bog)][1:6]
  stopifnot(
    "the six most important scenario-dependent predictors for raised bog changed" =
      setequal(top6, c("bio10", "gst", "gdd0", "gdd5", "gdd10", "ngd10")),
    "the warmth predictors are no longer nearly interchangeable" =
      S("bio10_cor_warmth_min") >= 0.95,
    "bio10 no longer shifts by almost one standard deviation" =
      shift("bio10") >= 0.8 && shift("bio10") < 1
  )
})
# Model-free description: growing-season precipitation "showed higher variable importance in
# the RF than annual precipitation (S1 Table)". S1 Table has two importance columns and the
# prose names neither, so it must hold in both
local({
  imp <- function(v, col) pr[[col]][pr$predictor == v]
  stopifnot(
    "growing-season precipitation is not more important than annual precipitation in both columns of S1 Table" =
      imp("gsp", "importance_all") > imp("bio12", "importance_all") &&
        imp("gsp", "importance_bog") > imp("bio12", "importance_bog")
  )
})
# Skill along the gradient, Discussion (ii), S5 Table: the production RF "almost never"
# calls absences raised bog above 17.50 degC; and the warm-truncation RFs "were trained on
# no cells" warmer than any training raised bog
stopifnot(
  "the production RF calls over 2% of warm absences raised bog (prose: almost never)" =
    max(S("prod_oob_fpr_peak"), S("prod_oob_fpr_beyond")) < 0.02,
  "a warm-truncation RF was trained on cells at 17.50 degC or warmer" = max(TRUNC_CUTS) < 17.5
)
# Discussion (ii): the share of the mapped polygons at 16-17 degC under SSP1-2.6, and the recall
# of the warm-truncation RFs there (Fig 5's bins).
mild_16_17 <- local({
  x <- rd(OUT, "pl2", "scenario_comparison_polygons.csv")$bio10_mild
  mean(x >= 16 & x < 17)
})
recall_16_17 <- vapply(c(16, 16.25, 16.5, 16.75), fb, numeric(1), "recall_bog")
# Which raised bogs persist, and their protection: the polygons kept and lost under SSP1-2.6 "occur largely in the same
# regions" (survey regions that hold both groups)
local({
  d <- rd(OUT, "pl2", "bog_restoration_protection.csv")
  d <- d[d$class_current == "bog" & d$class_mild %in% c("bog", "nonpeat"), ]
  both <- intersect(d$region[d$class_mild == "bog"], d$region[d$class_mild == "nonpeat"])
  stopifnot(
    "the polygons kept and lost no longer occur largely in the same regions" =
      all(tapply(d$region %in% both, d$class_mild, mean) > 0.9)
  )
})
rel <- rd(OUT, "pl2", "reliability_summary.csv")
rl <- function(scn, col) rel[[col]][rel$scenario == scn]
n_out <- function(scn) {
  round(rl(scn, "pct_outside_aoa") / 100 * rl(scn, "n_cells"))
}
relL <- rd(OUT, "pl2", "reliability_at_lyngstad.csv")
rL <- function(scn, col) relL[[col]][relL$scenario == scn]
## The two scenarios side by side: SSP1-2.6 (MILD) and SSP3-7.0 (HARSH)
MILD <- "ssp126"
HARSH <- "ssp370"
sc_clim <- rd(OUT, "pl2", "scenario_comparison_climate.csv")
scc <- function(s, col) sc_clim[[col]][sc_clim$scenario == s]
sc_area <- rd(OUT, "pl2", "scenario_comparison_area.csv")
sca <- function(s, cls, col = "argmax_km2") {
  sc_area[[col]][sc_area$scenario == s & sc_area$class == cls]
}
sc_cells <- rd(OUT, "pl2", "scenario_comparison_persistence_cells.csv")
trs <- rd("tables", "tbl_transitions_scenarios.csv")
# Polygons that go from class `cur` to class `fut` under a scenario
tr_sc <- function(cur, fut, s) {
  sum(trs[[paste0("n_", s)]][trs$class_current == cur & trs$class_future == fut])
}
stopifnot(
  # GUARDS: claims the prose on the two scenarios relies on
  "the polygon transitions do not add up to the raised-bog polygons of today" =
    sum(trs$n_ssp126[trs$class_current == "raised bog"]) == S("n_bog_today_polygons") &&
      tr_sc("raised bog", "raised bog", MILD) == S("n_bog_kept_mild") &&
      tr_sc("raised bog", "raised bog", HARSH) == S("n_bog_kept_harsh"),
  "SSP1-2.6 no longer takes most polygons predicted raised bog today out of the class" =
    S("n_bog_kept_mild") < 0.5 * S("n_bog_today_polygons"),
  "the lost polygons do not mostly become non-peat, or more than a few become other peatland" =
    tr_sc("raised bog", "non-peat", MILD) > 0.7 * S("n_bog_today_polygons") &&
      tr_sc("raised bog", "other peatland", MILD) < 0.1 * S("n_bog_today_polygons") &&
      tr_sc("raised bog", "other peatland", HARSH) < 0.02 * S("n_bog_today_polygons"),
  "a future cell exceeds the applicability threshold under SSP1-2.6 (the prose says none)" =
    n_out("future_ssp126") == 0 && rL("future_ssp126", "pct_outside_aoa") == 0,
  "the share of raised-bog cells in the figure caption and in the text differ" = isTRUE(all.equal(
    sh("future_ssp126", "bog") / sh("current", "bog") - 1,
    sca(MILD, "bog", "argmax_change_pct") / 100, tolerance = 0.02
  )),
  "SSP1-2.6 does not warm the raised-bog cells less than SSP3-7.0" = scc(
    MILD,
    "shift_bog_cells"
  ) <
    scc(HARSH, "shift_bog_cells"),
  "SSP3-7.0 keeps 5% or more of the raised-bog polygons (the prose says a handful)" = S(
    "n_bog_kept_harsh"
  ) <
    0.05 * S("n_bog_today_polygons"),
  "SSP1-2.6 does not lower the polygons' raised-bog score less than SSP3-7.0 on average (the prose says less)" = S(
    "polygon_pbog_change_mean_mild"
  ) >
    S("polygon_pbog_change_mean_harsh"),
  "SSP3-7.0 keeps more raised-bog polygons than SSP1-2.6" = S(
    "n_bog_kept_harsh"
  ) <
    S("n_bog_kept_mild"),
  "some of the mapped bogs lie beyond the warmest training bog under SSP1-2.6 (the prose says none do)" = S(
    "lyngstad_share_beyond_edge_mild"
  ) ==
    0,
  "a mapped raised bog exceeds the applicability threshold under SSP3-7.0 (the prose says none)" = rL(
    "future",
    "pct_outside_aoa"
  ) ==
    0,
  "the reliability summary covers a different set of mapped raised bogs from the rest of Results" = rL(
    "future",
    "n_polygons"
  ) ==
    S("n_polygons_scenario"),
  "SSP1-2.6 has more cells outside the applicability threshold than SSP3-7.0" = rl(
    "future_ssp126",
    "pct_outside_aoa"
  ) <=
    rl("future", "pct_outside_aoa")
)
## Restoration and protection of the mapped raised bogs (R/pl2_restorationProtection.R)
rp_tbl <- rd("tables", "tbl_restoration_protection.csv")
rp_set <- function(k) {
  settings$value[settings$script == "R/pl2_restorationProtection.R" & settings$setting == k]
}
stopifnot(
  # GUARDS: the Methods give these settings in words
  "the restoration/protection settings differ from the Methods (3 km link, 250 m beside, half the area, 21 December 2026)" = identical(
    as.numeric(c(rp_set("LINK_M"), rp_set("NEAR_M"), rp_set("PROT_SHARE"))),
    c(3000, 250, 0.5)
  ) &&
    rp_set("RESTORATION_SNAPSHOT") == "20261221",
  # GUARDS: claims the restoration and protection prose relies on
  "a raised bog with restoration work stays raised bog under SSP3-7.0 (the prose says none)" = S(
    "rp_n_restored_kept_harsh"
  ) ==
    0,
  "a raised bog with restoration work is not raised bog today (the prose splits them into kept and lost only)" = S(
    "rp_n_restored_not_today"
  ) ==
    0 &&
    S("rp_n_restored_kept_mild") + S("rp_n_restored_lost") == S("rp_n_restored"),
  "a candidate project in or beside a raised bog is on a bog that is not lost under both scenarios (the prose says all are)" = S(
    "rp_n_candidate_projects_on_lost"
  ) ==
    S("rp_n_candidate_projects_in") + S("rp_n_candidate_projects_beside"),
  "the persisting raised bogs are less often protected than the lost ones (the prose says if anything more)" = S(
    "rp_n_persist_protected"
  ) /
    S("rp_n_persist") >
    S("rp_n_lost_protected") / S("rp_n_lost"),
  "a raised bog in Namdalen and Fosen is protected (the prose says none)" = S(
    "rp_n_namdalen_protected"
  ) ==
    0,
  "the persisting raised bogs are not rated of higher conservation value (the prose says they are; 1 = highest)" = S(
    "rp_value_mean_persist"
  ) <
    S("rp_value_mean_lost") &&
    S("rp_value_wilcox_p") < 0.001 &&
    S("rp_value_region_coef") + 2 * S("rp_value_region_se") < 0
)
## Climate history of today's raised bogs (the third line of evidence)
# Shares are of bog pixels whose 2071-2100 climate lies outside the bio10 x bio12 range that
# any bog lived through since the assumed transition age t0 ("unprecedented"), per record.
CH <- function(ssp, rec, what) S(paste0("ch_", ssp, "_", rec, "_unprec_", what))
ch_rng <- function(ssp, what) {
  # the two records as a range, "26--36%", or one value if they round to the same
  v <- sort(round(100 * c(CH(ssp, "delta", what), CH(ssp, "epoch2", what))))
  if (v[1] == v[2]) paste0(v[1], "%") else paste0(v[1], "--", v[2], "%")
}
ch_tbl <- rd("tables", "tbl_climatehistory.csv")
stopifnot(
  "a bog pixel has no deglaciation date (S2 Text says every pixel has one)" = S(
    "ch_n_no_icefree"
  ) ==
    0,
  # GUARDS: claims the climate-history prose relies on
  "SSP3-7.0: fewer than 95% of bog pixels unprecedented somewhere in the outer t0 range" = all(
    c(
      CH("ssp370", "delta", "min_outer"),
      CH("ssp370", "epoch2", "min_outer")
    ) >=
      0.95
  ),
  "SSP1-2.6: the unprecedented share does not fall below 50% inside the core t0 band" = all(
    c(CH("ssp126", "delta", "band_hi"), CH("ssp126", "epoch2", "band_hi")) < 0.5
  ),
  "SSP3-7.0: the annotated t0 is not the old edge of the outer range, or the share is lower at a younger t0 (prose: 'the oldest plausible age, and more do if they are younger')" = S(
    "ch_ssp370_t0_annot"
  ) ==
    S("ch_t0_outer_hi") &&
    all(
      c(
        CH("ssp370", "delta", "min_outer"),
        CH("ssp370", "epoch2", "min_outer")
      ) ==
        c(CH("ssp370", "delta", "annot"), CH("ssp370", "epoch2", "annot"))
    ),
  "SSP1-2.6: the unprecedented share at the young edge of the core band is not a majority" = all(
    c(CH("ssp126", "delta", "band_lo"), CH("ssp126", "epoch2", "band_lo")) > 0.5
  ),
  "a sensitivity (raw TraCE21k, bio18) changes a scenario's conclusion at the old edge of the core t0 band (Results say none does)" = all(
    c(S("ch_ssp370_raw_unprec_band_hi"), S("ch_ssp370_bio18_unprec_band_hi")) > 0.9,
    c(S("ch_ssp126_raw_unprec_band_hi"), S("ch_ssp126_bio18_unprec_band_hi")) < 0.5
  ),
  "SSP1-2.6: the precedent at the old edge of the core t0 band is not thin (density region, own past)" = all(
    c(CH("ssp126", "delta", "band_hi_density"), CH("ssp126", "epoch2", "band_hi_density")) > 0.4,
    c(CH("ssp126", "delta", "band_hi_own"), CH("ssp126", "epoch2", "band_hi_own")) > 0.9
  )
)
## Loss criteria and the footprint check (pl2_calibrationCheck.R)
crit <- rd(OUT, "pl2", "scenario_comparison_criteria.csv")
POP_ARG <- "argmax bog today (Norway)"
POP_MAP <- "mapped bog (footprint)"
POP_SAME <- "P(bog) >= cut today (Norway)" # the same cut applied today and in the future
FLIP <- "class flip (argmax bog)"
P10 <- "balanced P(bog) >= reference P10"
cr <- function(pop, s, crit_name, col = "pct_suitable") {
  crit[[col]][
    crit$population == pop & crit$scenario == s & crit$criterion == crit_name
  ]
}
ref_p10 <- cr(POP_ARG, "current", P10, "threshold")
# Methods: "A score that high always wins the class" holds only above one half
stopifnot(ref_p10 > 0.5)
crit_sweep <- rd(OUT, "pl2", "scenario_comparison_criteria_sweep.csv")
swp <- function(pop, s, cut, col = "pct_suitable") {
  ok <- crit_sweep$population == pop &
    crit_sweep$scenario == s &
    !crit_sweep$is_reference
  crit_sweep[[col]][ok & abs(crit_sweep$cut - cut) < 1e-9]
}
max_pbog <- function(pop, s) {
  crit_sweep$max_pbog[crit_sweep$population == pop & crit_sweep$scenario == s][
    1
  ]
}
crit_agree <- rd(OUT, "pl2", "scenario_comparison_criteria_agreement.csv")
cal_fp <- rd(OUT, "pl2", "calibration_footprint.csv") |>
  filter(population == "footprint", probabilities == "oob", rule == "argmax")
cal_ref <- rd(OUT, "pl2", "calibration_reference.csv") |>
  filter(source == "reference fit")
cal_trees <- rd(OUT, "pl2", "calibration_oob_trees.csv")
stopifnot(
  # GUARD (J3): the prose says every mapped raised-bog cell in the domain is a training cell
  "mapped raised-bog cells in the footprint differ from the Norwegian training bogs" = cal_fp$n_mapped_bog ==
    fr("raised bog", "Norway")
)
stopifnot(
  # GUARDS: claims the loss-criterion prose relies on
  "class-flip persistence no longer reproduces pl2_compareScenarios.R" = cr(
    POP_ARG,
    MILD,
    FLIP,
    "cells_suitable"
  ) ==
    sum(sc_cells$cells[
      sc_cells$persist %in% c("bog under both", "bog under ssp126 only")
    ]),
  "class-flip persistence under SSP3-7.0 no longer reproduces pl2_compareScenarios.R" = cr(
    POP_ARG,
    HARSH,
    FLIP,
    "cells_suitable"
  ) ==
    sum(sc_cells$cells[
      sc_cells$persist %in% c("bog under both", "bog under ssp370 only")
    ]),
  "the strict criterion keeps a cell that the class criterion drops" = !any(
    crit_agree$p10 & !crit_agree$flip
  ),
  "a raised-bog cell passes the strict criterion under SSP3-7.0 (the prose says none)" = all(
    c(cr(POP_ARG, HARSH, P10), cr(POP_MAP, HARSH, P10)) == 0
  ),
  "the class criterion keeps 1% or more under SSP3-7.0 (the prose says practically none)" = all(
    c(cr(POP_ARG, HARSH, FLIP), cr(POP_MAP, HARSH, FLIP)) < 1
  ),
  "a polygon passes the strict criterion under SSP3-7.0 (the prose says none)" = S(
    "n_bog_strict_harsh"
  ) ==
    0,
  "a polygon passes the strict criterion under SSP1-2.6 (the prose says none)" = S(
    "n_bog_strict_mild"
  ) ==
    0,
  "the offsets of the mapped bogs cover other polygons than the scenario table" = S(
    "n_polygons_offset"
  ) ==
    S("n_polygons_scenario"),
  "more than one mapped polygon lies outside the projection domain (the prose says one)" = S(
    "n_lyngstad_polygons"
  ) -
    S("n_polygons_scenario") ==
    1,
  "the polygons of the scenario prose are not those of tbl-transitions" = S(
    "n_polygons_scenario"
  ) ==
    sum(rd("tables", "tbl_transitions.csv")$n_polygons),
  "the strict criterion keeps 1% or more under SSP1-2.6 (the prose says practically none)" = cr(
    POP_ARG,
    MILD,
    P10
  ) <
    1 &&
    cr(POP_MAP, MILD, P10) < 1,
  "the strict cut is below 0.5 (the prose places it above the steep part of the sweep)" = ref_p10 >
    0.5
)
## Which bogs persist under SSP1-2.6 (pl2_persistenceSeparation.R) ####
pers_sep <- rd(OUT, "pl2", "persistence_separability.csv")
ps <- function(set, km) {
  pers_sep$block_cv_auc[pers_sep$set == set & pers_sep$block_km == km]
}
PS_KM <- sort(unique(pers_sep$block_km))
pers_uni <- rd(OUT, "pl2", "persistence_univariate.csv") |>
  filter(what == "current")
pu <- function(v) {
  a <- pers_uni$auc[pers_uni$variable == v]
  max(a, 1 - a)
}
pers_nn <- rd(OUT, "pl2", "persistence_nearest_neighbour.csv")
pers_n <- rd(OUT, "pl2", "persistence_blocks.csv") |>
  filter(block_km == min(block_km)) |>
  group_by(y) |>
  summarise(n = sum(n))
stopifnot(
  # GUARDS: claims the persistence prose relies on
  "persisting polygons in the exploration differ from the class-flip count" = pers_n$n[
    pers_n$y
  ] ==
    S("n_bog_kept_mild"),
  # The prose: gdd10 alone keeps its separation across the largest blocks, while the
  # static set loses much of its separation (it recognises places) and ends below gdd10.
  "gdd10 alone no longer separates persist from lost across the largest blocks" = ps(
    "gdd10_only",
    max(PS_KM)
  ) >=
    0.85,
  "static predictors keep their separation across the largest blocks" = ps(
    "static",
    max(PS_KM)
  ) <
    ps("static", min(PS_KM)) - 0.1,
  "static predictors are not below gdd10 alone across the largest blocks" = ps(
    "static",
    max(PS_KM)
  ) <
    ps("gdd10_only", max(PS_KM)) - 0.05
)
part <- rd("tables", "tbl_partitions.csv")
stopifnot(
  # GUARD: Methods say that each leave-one-partition-out forest keeps four fifths
  # of the raised-bog cells (not of all cells: partition 1 holds most of them)
  "a leave-one-partition-out forest does not keep four fifths of the raised bogs" =
    all(abs(1 - part$n_bog / sum(part$n_bog) - 0.8) < 0.005)
)
wts <- rd(OUT, "pl2", "weights_feature_data_partitioning.csv") |>
  filter(method == "Balanced Random Forest")
static_share <- sum(wts$median[!wts$dynamic]) / sum(wts$median)

## Data blocks ####
eu_alloc <- rd(OUT, "pl0", "eu_absence_allocation.csv")
# European non-peat strata wholly beyond the warmest Norwegian training cell
np_warm <- eu_alloc |>
  filter(
    response == "nonpeat",
    bio10_from >= S("no_train_bio10_max"),
    drawn > 0
  )
# Other-peatland cells drawn in the same warm strata; the prose says "all the candidates
# there", so every warm other-peatland stratum must have been drawn out
op_warm <- eu_alloc |>
  filter(
    response == "otherpeat",
    bio10_from >= S("no_train_bio10_max"),
    available > 0
  )
stopifnot(
  "warm other-peatland strata no longer drawn out (Results, Training data)" = all(
    op_warm$drawn == op_warm$available
  ),
  "warm non-peat and other-peatland strata differ (Results, Training data)" = min(
    op_warm$bio10_from
  ) ==
    min(np_warm$bio10_from)
)
# Share of European non-peat absences above 18 °C (the warm band of the occupancy grid):
# what a random draw from the candidates would give, against the stratified draw
eu_np_warm18 <- eu_alloc |>
  filter(response == "nonpeat") |>
  summarise(
    random = sum(available[bio10_from >= 18]) / sum(available),
    drawn = sum(drawn[bio10_from >= 18]) / sum(drawn)
  ) |>
  unlist()
msk <- tibble::deframe(rd(OUT, "pl0", "eu_mask_summary.csv"))
aud <- rd(OUT, "pl0", "eu_presence_audit.csv")
aud_col <- function(set, col) aud[[col]][aud$set == set]
dem_res <- rd(OUT, "pl0", "eu_terrain_dem_resolution.csv")
lin <- rd(OUT, "pl0", "eu_presence_lineage.csv")
stopifnot(
  "EU presence lineage does not add up to the presence cells in the figure layer" = sum(
    lin$cells
  ) ==
    S("n_eu_presence_cells")
)
aud_bio10 <- function(set) {
  # "min / q25 / median / q75 / max" of the native bio10 at the set's presence points
  v <- as.numeric(strsplit(aud_col(set, "bio10_min_q25_med_q75_max"), " / ")[[
    1
  ]])
  setNames(v, c("min", "q25", "median", "q75", "max"))
}
stopifnot(
  # GUARD: Results read the discarded sites' maximum against the plot-confirmed sites'
  # as "the sites that were used", so it must be the warmer of the two retained sets
  "a retained presence set is now warmer than the plot-confirmed one" = aud_bio10(
    "large sites with Q11, retained"
  )[["max"]] >=
    aud_bio10("small sites, retained")[["max"]]
)
