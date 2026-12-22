# Pipeline configuration ####

# Two things live here, and every script that has either sources this file:
#
#  1. Constants that more than one script must agree on. The future scenario and GCM
#     were defined independently in pl0_downloadCHELSA.R and pl0_collatePredictors.R;
#     had they drifted apart, the filename filter in the second would have matched
#     nothing and the future stack would have been silently empty. The response levels
#     were typed out in six scripts.
#
#  2. A registry for the design constants each script sets (absences per bog, partition
#     count, tree count, bins, bootstrap reps, the calibrating arm, ...). They stay
#     defined in the script they belong to, next to the reasoning; record_settings()
#     copies them into output/pipeline_settings.csv so a reviewer can confirm the
#     configuration of a run from one file. RUNALL prints that table at the end of a run.

## Shared constants ####

# CHELSA CMIP6 scenario and GCM for the 2071-2100 stack. pl0_downloadCHELSA.R fetches
# these files; pl0_collatePredictors.R stacks only files whose names carry both.
FUTURE_SCENARIO <- "ssp370"
FUTURE_GCM <- "GFDL-ESM4"

# The milder parallel leg. The model is fitted once and never sees either scenario, so
# FUTURE_SCENARIO stays the primary (its files and layers keep their unsuffixed names:
# scenario_future.tif, future_* prediction layers) and every extra scenario is a projection
# written next to it with a "_<ssp>" suffix. Download and predictor collation loop over
# FUTURE_SCENARIOS; nothing upstream of the projection depends on which scenarios exist.
MILD_SCENARIO <- "ssp126"
FUTURE_SCENARIOS <- c(FUTURE_SCENARIO, MILD_SCENARIO)

# "" for the primary scenario, "_ssp126" for the others: the suffix on file and layer names.
scenario_suffix <- function(ssp) if (ssp == FUTURE_SCENARIO) "" else paste0("_", ssp)

# The 3-class response, in the order every probability matrix, confusion table and
# prediction layer uses.
RESPONSE_LEVELS <- c("nonpeat", "otherpeat", "bog")

# The one predictor the cross-validation partitions are cut on AND the skill/reliability
# curves are indexed on (as a signed offset from the training bogs). It is also the axis
# of the climate-stratified absence draw. Warmest-quarter temperature is the axis the
# projection travels; pinning it here replaces a data-driven choice (top-importance
# materially shifting predictor) that picked a different, collinear temperature predictor
# after the gsp rerun and left the partitions and the curves on different axes.
PARTITION_AXIS <- "bio10"

# Width, in 250 m cells, of the bog-edge buffer withheld from the absence population in
# BOTH blocks: every cell a mapped bog touches is dilated by this many cells (a square,
# queen-neighbourhood dilation) and none of the result may be drawn as an absence. Spec
# diff D7 exists because the EU exclusion mask had this buffer and the Norway block did
# not; one constant, read by pl0_collateEuropeanRaisedBog.R (rule 4) and
# pl0_labelNorwayBlock.R, is what keeps the two rules the same. 0 means no dilation.
BOG_EDGE_BUFFER_CELLS <- 1L

# Snapshot date (YYYYMMDD) of the two live registers read against the raised-bog fates:
# Statsforvalteren's mire-restoration register and Miljødirektoratet's protected areas.
# Both change from week to week. pl0_collateRestorationProtection.R downloads a snapshot
# only if its folder under data/ does not exist yet, so a rerun reproduces the same data
# and a new date fetches a new one; pl2_restorationProtection.R reads the snapshot named here.
RESTORATION_SNAPSHOT <- "20261221"

## CHELSA no-data conventions ####

# These three constants describe how CHELSA encodes "the quantity does not occur here",
# and they live here because TWO code paths now have to agree on them: the Norwegian
# block reads its predictors off a projected 250 m raster, the EU block point-extracts
# from the native grid (see extract_native_predictors() in R/functions.R). They were
# previously written out in pl0_collatePredictors.R alone, with the raster path filling
# gdd5 in the Norway stack but not in the EU one -- the asymmetry logged as notebook
# open issue 1 on 2026-09-14. One list, sourced by both paths, is what stops that
# recurring.

# Threshold quantities are truncated to positive values, so a cell where the quantity is
# really 0 arrives as NA rather than as zero. gsp joins them only after its sentinel is
# masked (below): no growing season, no growing-season precipitation.
THRESHOLD_VARS <- c("gdd5", "gdd10", "gst", "swe", "gsp")

# gsp is stored as an unsigned 32-bit integer with a 0.1 scale factor and NO NoData tag,
# so where the growing season has zero length the sentinel 4294967295 is read as a real
# value and scaled to 4.29e8 mm. The gdd/gst/swe layers carry a NoData tag and arrive as
# NA; gsp did not, and the sentinel reached the modelling frame in 8,987 training rows
# (notebook 2026-09-12). It must be masked on the NATIVE grid, before any bilinear step,
# because interpolation blends a sentinel into its neighbours and those blends cannot be
# recognised afterwards -- which is equally true of project() and of a bilinear extract.
SENTINEL_VARS <- c("gsp")
MAX_PLAUSIBLE <- c(gsp = 1e5) # mm; the wettest cells in the frame are ~7,000

## Settings registry ####

SETTINGS_PATH <- "output/pipeline_settings.csv"

# record_settings("R/pl2_evaluate.R", NTREE = 1000, ...) replaces that script's rows in
# the registry and leaves every other script's rows alone, so the file always reflects
# the last run of each script. One call per script; vectors are stored ";"-joined.
record_settings <- function(script, ...) {
  vals <- list(...)
  stopifnot(length(vals) > 0, !is.null(names(vals)), all(nzchar(names(vals))))
  rows <- data.frame(
    script = script,
    setting = names(vals),
    value = vapply(
      vals,
      function(v) paste(format(v, trim = TRUE), collapse = ";"),
      character(1)
    ),
    stringsAsFactors = FALSE
  )
  dir.create(dirname(SETTINGS_PATH), showWarnings = FALSE, recursive = TRUE)
  old <- if (file.exists(SETTINGS_PATH)) {
    read.csv(SETTINGS_PATH, stringsAsFactors = FALSE)
  } else {
    rows[0, ]
  }
  old <- old[old$script != script, , drop = FALSE]
  write.csv(rbind(old, rows), SETTINGS_PATH, row.names = FALSE)
  invisible(rows)
}

## Run review ####

# The small tables that carry the results. RUNALL.R copies them to output/_previous/
# before a run and diffs them afterwards; tools/audit_digest.qmd shows the same diff.
# Unchanged code should give an empty diff (the fold fits are seeded); a changed number
# then points at exactly the script to re-read.
SUMMARY_FILES <- c(
  "output/pl0/no_block_summary.csv",
  "output/pl0/eu_mask_summary.csv",
  "output/pl0/eu_domain_summary.csv",
  "output/pl2/modeling_frame_summary.csv",
  "output/pl2/modeling_frame_predictor_ranges.csv",
  "output/pl2/weights_feature_data_partitioning.csv",
  "output/pl2/di_ruler_summary.csv",
  "output/pl2/occupancy_grid.csv",
  "output/pl2/metrics_cv_topfeature.csv",
  "output/pl2/cv_novelty_coverage.csv",
  "output/pl2/oob_metrics_production.csv",
  "output/pl2/lyngstad_transitions.csv",
  "output/pl2/error_profiles_bio10_bins.csv",
  "output/pl2/error_profiles_by_bin.csv",
  "output/pl2/error_profiles_by_model.csv",
  "output/pl2/reliability_summary.csv",
  "output/pl2/reliability_at_lyngstad.csv",
  "output/pl2/scenario_comparison_area.csv",
  "output/pl2/scenario_comparison_persistence_cells.csv",
  "output/pl2/persistence_separability.csv",
  "output/pl2/restoration_protection_summary.csv"
)

# One line per summary file: how many cells changed, the largest absolute numeric change,
# and which columns moved. Non-numeric columns count as changed on any inequality.
diff_summary <- function(f, prev_dir = "output/_previous", tol = 1e-9, label = f) {
  prev <- file.path(prev_dir, basename(f))
  if (!file.exists(f)) {
    return(sprintf("%-52s not written by this run", label))
  }
  if (!file.exists(prev)) {
    return(sprintf("%-52s no previous copy", label))
  }
  a <- read.csv(prev, stringsAsFactors = FALSE, check.names = FALSE)
  b <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (!identical(names(a), names(b)) || nrow(a) != nrow(b)) {
    return(sprintf(
      "%-52s shape changed: %d x %d -> %d x %d",
      label,
      nrow(a),
      ncol(a),
      nrow(b),
      ncol(b)
    ))
  }
  changed <- vapply(
    names(b),
    function(k) {
      x <- a[[k]]
      y <- b[[k]]
      if (is.numeric(x) && is.numeric(y)) {
        sum(
          xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & abs(x - y) > tol)
        )
      } else {
        sum(xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & x != y))
      }
    },
    integer(1)
  )
  max_abs <- max(c(
    0,
    unlist(lapply(names(b), function(k) {
      x <- a[[k]]
      y <- b[[k]]
      if (is.numeric(x) && is.numeric(y)) {
        abs(x - y)[!is.na(x) & !is.na(y)]
      } else {
        numeric(0)
      }
    }))
  ))
  if (sum(changed) == 0) {
    return(sprintf("%-52s unchanged", label))
  }
  sprintf(
    "%-52s %d cells changed, max |diff| %.4g, in: %s",
    label,
    sum(changed),
    max_abs,
    paste(names(changed)[changed > 0], collapse = ", ")
  )
}
