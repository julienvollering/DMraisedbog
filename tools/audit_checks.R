# Audit checks over the pipeline's outputs ####

# Read-only: this file computes checks and small tables from what the last pipeline run
# left under output/, and writes nothing. tools/audit_digest.qmd sources it and displays
# the result; it can also be run on its own (Rscript --vanilla tools/audit_checks.R) for
# the pass/fail table alone. Plan: plan_qualityControl.md, Part B.
#
# Two roots, because a worktree has the code but not the (gitignored, shared) outputs:
#   AUDIT_CODE_ROOT  where R/, ms/ and review/ are read from   (default ".")
#   AUDIT_DATA_ROOT  where output/ is read from               (default: the code root)
#
# Every check is one row of `checks`: pass, warn, fail, or error (the check itself could
# not be evaluated, e.g. a missing file). A check never stops the digest.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(terra)
})

code_root <- Sys.getenv("AUDIT_CODE_ROOT", ".")
data_root <- Sys.getenv("AUDIT_DATA_ROOT", code_root)
out <- function(...) file.path(data_root, "output", ...)

# RESPONSE_LEVELS, PARTITION_AXIS, MAX_PLAUSIBLE, SUMMARY_FILES, diff_summary(), and the
# land-use screen helper with its thresholds.
source(file.path(code_root, "R/config.R"))
source(file.path(code_root, "R/functions.R"))

## Check registry ####

checks <- tibble(
  section = character(),
  id = character(),
  check = character(),
  status = character(),
  detail = character()
)

# `expr` must evaluate to list(ok = <logical>, detail = <string>). It is evaluated inside
# tryCatch, so a check that cannot run is reported as "error" with the message.
run_check <- function(section, id, description, expr, fail_as = "fail") {
  res <- tryCatch(
    expr,
    error = function(e) list(ok = NA, detail = paste("ERROR:", conditionMessage(e)))
  )
  # A check may set its own fail status (res$fail_as) when how bad a failure is depends on
  # what it found.
  if (!is.null(res$fail_as)) fail_as <- res$fail_as
  status <- if (is.na(res$ok)) "error" else if (isTRUE(res$ok)) "pass" else fail_as
  checks <<- add_row(
    checks,
    section = section,
    id = id,
    check = description,
    status = status,
    detail = as.character(res$detail)
  )
  invisible(res$ok)
}

fmt <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)

## Inputs ####

# The scripts in RUNALL order, read from its source rather than by running it.
runall_src <- readLines(file.path(code_root, "R/RUNALL.R"), warn = FALSE)
runall_src <- runall_src[!grepl("^\\s*#", runall_src)]
pipeline_scripts <- unique(gsub(
  '"',
  "",
  unlist(regmatches(runall_src, gregexpr('"R/pl[0-9]_[^"]+\\.R"', runall_src)))
))

# Read the times as text: RUNALL writes local wall-clock time, and readr would parse it
# as UTC, shifting it against file modification times by the UTC offset.
manifest <- read_csv(
  out("run_manifest.csv"),
  col_types = cols(.default = "c", minutes = "d", n_files = "i")
) |>
  mutate(
    start = as.POSIXct(start, tz = ""),
    end = as.POSIXct(end, tz = "")
  )
settings <- read_csv(
  out("pipeline_settings.csv"),
  col_types = "ccc"
)
setting <- function(script, name) {
  v <- settings$value[settings$script == script & settings$setting == name]
  if (length(v) != 1) stop("setting not found: ", script, " / ", name)
  v
}

frame_all <- read_csv(out("pl2/modeling_frame_regional.csv"), show_col_types = FALSE)
frame <- filter(frame_all, scenario == "current")
frame_future <- filter(frame_all, scenario != "current")
part <- read_csv(
  out("pl2/modeling_frame_regional_partitioned_topfeature.csv"),
  show_col_types = FALSE
) |>
  filter(scenario == "current")
cvp <- read_csv(out("pl2/predictions_cv_topfeature.csv"), show_col_types = FALSE)
ruler <- readRDS(out("pl2/di_ruler_production.rds"))
profiles <- readRDS(out("pl2/error_profiles.rds"))
weights_tbl <- read_csv(
  out("pl2/weights_feature_data_partitioning.csv"),
  show_col_types = FALSE
)
importance <- read_csv(out("pl2/variable_importance_brf.csv"), show_col_types = FALSE)
no_summary <- read_csv(out("pl0/no_block_summary.csv"), show_col_types = FALSE)
eu_mask_summary <- read_csv(out("pl0/eu_mask_summary.csv"), show_col_types = FALSE)
oob <- read_csv(out("pl2/oob_metrics_production.csv"), show_col_types = FALSE)

# Columns that are bookkeeping, never predictors.
BOOKKEEPING <- c("scenario", "response", "dataset", "x", "y", "partition", "envelope_side")
predictors <- setdiff(names(frame), BOOKKEEPING)
quantity <- function(tbl, q) tbl$value[tbl$quantity == q]

## 1 Provenance ####

last_ok <- manifest |>
  filter(status == "ok") |>
  group_by(script) |>
  slice_max(end, n = 1, with_ties = FALSE) |>
  ungroup()
last_attempt <- manifest |>
  group_by(script) |>
  slice_max(end, n = 1, with_ties = FALSE) |>
  ungroup()

provenance <- tibble(order = seq_along(pipeline_scripts), script = pipeline_scripts) |>
  left_join(
    select(last_ok, script, last_ok_end = end, minutes, n_files, files),
    by = "script"
  ) |>
  left_join(
    select(last_attempt, script, last_attempt_end = end, last_status = status),
    by = "script"
  )

run_check(
  "Provenance",
  "P1",
  "Every RUNALL script has a successful run in the manifest",
  {
    miss <- provenance$script[is.na(provenance$last_ok_end)]
    list(ok = length(miss) == 0, detail = paste(c(miss, "none missing")[1:max(1, length(miss))], collapse = ", "))
  }
)
run_check(
  "Provenance",
  "P2",
  "The latest attempt of every script succeeded",
  {
    bad <- provenance$script[!is.na(provenance$last_status) & provenance$last_status != "ok"]
    list(ok = length(bad) == 0, detail = if (length(bad)) paste(bad, collapse = ", ") else "all ok")
  },
  fail_as = "warn"
)

# Stale inputs. For each script: the output/ paths written literally in its source, minus
# the files it writes itself (per its manifest row). An input modified after the script's
# last successful run started means the script has not seen the current version of it.
# Literal paths only, so inputs built with paste() are missed: a lower bound on staleness.
script_inputs <- function(script) {
  src <- readLines(file.path(code_root, script), warn = FALSE)
  src <- sub("#.*$", "", src)
  p <- unique(unlist(regmatches(src, gregexpr('"output/[^"*]+\\.[A-Za-z0-9]+"', src))))
  sub("^output/", "", gsub('"', "", p))
}
stale <- bind_rows(lapply(seq_len(nrow(provenance)), function(i) {
  s <- provenance$script[i]
  row <- last_ok[last_ok$script == s, ]
  if (nrow(row) == 0) return(NULL)
  own <- strsplit(coalesce(row$files, ""), ";")[[1]]
  inp <- setdiff(script_inputs(s), own)
  inp <- inp[file.exists(out(inp))]
  if (length(inp) == 0) return(NULL)
  mt <- file.mtime(out(inp))
  newer <- inp[mt > row$start]
  if (length(newer) == 0) return(NULL)
  tibble(
    script = s,
    last_ok_start = row$start,
    input = newer,
    input_modified = mt[mt > row$start]
  )
}))
# A warning, not a failure: an input can be rewritten with unchanged content (a partial
# rerun that touched other rows or layers). The table in the digest names the files, so
# the notebook entry for that date can confirm the rewrite was harmless, or not.
run_check(
  "Provenance",
  "P3",
  "No script's literal inputs were modified after its last successful run started",
  list(
    ok = nrow(stale) == 0,
    detail = if (nrow(stale) == 0) "no stale inputs found" else
      sprintf("%d script(s) with newer inputs: %s", n_distinct(stale$script),
              paste(basename(unique(stale$script)), collapse = ", "))
  ),
  fail_as = "warn"
)

## 2 Settings ####

settings_shared <- settings |>
  group_by(setting) |>
  filter(n_distinct(script) > 1) |>
  arrange(setting, script) |>
  summarise(
    scripts = paste(basename(script), collapse = "; "),
    values = paste(value, collapse = " | "),
    agree = n_distinct(value) == 1,
    .groups = "drop"
  )

# Settings that the design requires to be equal across the two blocks.
MUST_AGREE <- c(
  "absences_per_bog_per_class",
  "landuse_max_human_pct",
  "landuse_max_nonland_pct",
  "bio10_stratum_width",
  "absence_allocation"
)
for (s in MUST_AGREE) {
  # Recorded by only one block: agreement cannot be verified, which is a gap in the
  # registry rather than a disagreement.
  n_rec <- sum(settings$setting == s)
  run_check(
    "Settings",
    paste0("S-", s),
    sprintf("`%s` is recorded by more than one script and agrees", s),
    {
      v <- settings$value[settings$setting == s]
      list(
        ok = length(v) >= 2 && n_distinct(v) == 1,
        detail = sprintf(
          "%s: %s",
          paste(basename(settings$script[settings$setting == s]), collapse = ", "),
          paste(unique(v), collapse = " | ")
        )
      )
    },
    fail_as = if (n_rec < 2) "warn" else "fail"
  )
}
run_check(
  "Settings",
  "S-other",
  "Any other setting name shared by several scripts has one value",
  {
    d <- filter(settings_shared, !agree, !setting %in% MUST_AGREE)
    list(ok = nrow(d) == 0, detail = if (nrow(d)) paste(d$setting, collapse = ", ") else "all agree")
  },
  fail_as = "warn"
)

## 3 Lineage ####

frame_counts <- frame |> count(dataset, response, name = "rows")
n_of <- function(ds, resp) frame_counts$rows[frame_counts$dataset == ds & frame_counts$response == resp]
n_part <- part |> count(dataset, response, name = "rows_partitioned")

lineage <- tibble(
  step = c(
    "NO: bog cells (pl0_labelNorwayBlock.R)",
    "NO: absences drawn per class (pl0_labelNorwayBlock.R)",
    "EU: presence cells, before screen (pl0_collateEuropeanRaisedBog.R)",
    "Frame: NO bog / otherpeat / nonpeat",
    "Frame: EU bog / otherpeat / nonpeat",
    "Frame: current rows, total",
    "Partitioned frame: current rows",
    "DI ruler: training rows",
    "CV predictions: LOPO rows",
    "CV predictions: pairwise rows",
    "Production OOB: rows (sum of n_true)"
  ),
  value = c(
    quantity(no_summary, "bog cells"),
    quantity(no_summary, "absences drawn per class"),
    quantity(eu_mask_summary, "presence cells total"),
    paste(n_of("NO", "bog"), n_of("NO", "otherpeat"), n_of("NO", "nonpeat"), sep = " / "),
    paste(n_of("EU", "bog"), n_of("EU", "otherpeat"), n_of("EU", "nonpeat"), sep = " / "),
    fmt(nrow(frame)),
    fmt(nrow(part)),
    fmt(ruler$n_train),
    fmt(sum(cvp$arm == "lopo")),
    fmt(sum(cvp$arm == "pairwise")),
    fmt(sum(oob$n_true))
  )
)

k_part <- n_distinct(part$partition)
run_check(
  "Lineage",
  "L1",
  "NO bog rows in the frame equal the bog cells of the Norway block",
  list(
    ok = n_of("NO", "bog") == as.numeric(quantity(no_summary, "bog cells")),
    detail = sprintf("frame %s, block %s", n_of("NO", "bog"), quantity(no_summary, "bog cells"))
  )
)
for (ds in c("NO", "EU")) {
  script <- if (ds == "NO") "R/pl0_labelNorwayBlock.R" else "R/pl0_sampleEUabsences.R"
  run_check(
    "Lineage",
    paste0("L2-", ds),
    sprintf("%s absences per class = absences_per_bog_per_class x %s bog rows", ds, ds),
    {
      per <- as.numeric(setting(script, "absences_per_bog_per_class"))
      target <- per * n_of(ds, "bog")
      got <- c(n_of(ds, "otherpeat"), n_of(ds, "nonpeat"))
      list(
        ok = all(got == target),
        detail = sprintf("target %s; otherpeat %s, nonpeat %s", fmt(target), fmt(got[1]), fmt(got[2]))
      )
    }
  )
}
run_check(
  "Lineage",
  "L3",
  "EU bog rows in the frame equal the EU presence cells that pass the land-use / water screen",
  {
    # The screen drops presence cells by design (cells over half water or human land), so
    # the frame is compared with the screened count, recomputed here from Presences_EU on
    # the same rule pl0_sampleEUabsences.R and pl2_createModelingFrame.R apply. The
    # pre-screen total from eu_mask_summary.csv is reported for the lineage.
    pres <- terra::vect(file.path(data_root, "data/DMraisedbog.gpkg"), layer = "Presences_EU")
    grid_250m <- rast(out("pl0/epm_map_cat_250m.tif"))
    xy <- as_tibble(terra::crds(pres)) |>
      mutate(cell = cellFromXY(grid_250m, cbind(x, y))) |>
      filter(!is.na(cell)) |>
      distinct(cell, .keep_all = TRUE)
    keep <- landuse_screen_keep(
      xy,
      screen_path = out("pl0/landuse_screen_250m.tif"),
      verbose = FALSE
    )
    a <- as.numeric(quantity(eu_mask_summary, "presence cells total"))
    s <- sum(keep)
    b <- n_of("EU", "bog")
    list(
      ok = s == b && nrow(xy) == a,
      detail = sprintf(
        "%s presence cells (summary %s), %s removed by the screen -> %s screened; frame %s",
        nrow(xy), a, sum(!keep), s, b
      )
    )
  }
)
run_check(
  "Lineage",
  "L4",
  "Partitioning keeps every current row, per dataset x class",
  {
    j <- full_join(frame_counts, n_part, by = c("dataset", "response"))
    list(ok = all(j$rows == j$rows_partitioned, na.rm = FALSE), detail = sprintf("%s -> %s rows", fmt(nrow(frame)), fmt(nrow(part))))
  }
)
run_check(
  "Lineage",
  "L5",
  "DI ruler was frozen on the full current frame",
  list(ok = ruler$n_train == nrow(frame), detail = sprintf("ruler %s, frame %s", fmt(ruler$n_train), fmt(nrow(frame))))
)
run_check(
  "Lineage",
  "L6",
  "CV predictions: each row once under LOPO, (k-1) times under pairwise and cumulative, once per threshold below it under truncation",
  {
    lo <- sum(cvp$arm == "lopo")
    pw <- sum(cvp$arm == "pairwise")
    cu <- sum(cvp$arm == "cumulative")
    # Truncation: each row once per threshold at or below its bio10.
    thr <- as.numeric(sub("^below-", "", unique(cvp$train_partition[cvp$arm == "truncation"])))
    tr_expected <- sum(vapply(thr, function(t) sum(part$bio10 >= t), numeric(1)))
    tr <- sum(cvp$arm == "truncation")
    list(
      ok = lo == nrow(part) && pw == (k_part - 1) * nrow(part) && cu == (k_part - 1) * nrow(part) &&
        length(thr) > 0 && tr == tr_expected,
      detail = sprintf("k = %d; LOPO %s, pairwise %s, cumulative %s, truncation %s (expected %s), frame %s",
                       k_part, fmt(lo), fmt(pw), fmt(cu), fmt(tr), fmt(tr_expected), fmt(nrow(part)))
    )
  }
)
run_check(
  "Lineage",
  "L7",
  "Production OOB counts per class (scored + never OOB) equal the frame's class totals",
  {
    # A bog row is OOB in only ~1.4% of the production trees, so a few can be in-bag in
    # every tree and have no OOB prediction; pl2_predict.R leaves them out of the metrics
    # and records them as n_never_oob. Only rows lost any other way are a lineage error.
    tot <- frame |> count(response)
    if ("n_never_oob" %in% names(oob)) {
      j <- inner_join(tot, select(oob, response = class, n_true, n_never_oob), by = "response")
      list(
        ok = nrow(j) == 3 && all(j$n == j$n_true + j$n_never_oob),
        detail = paste(sprintf("%s %s + %s never OOB / %s", j$response, j$n_true, j$n_never_oob, j$n), collapse = "; ")
      )
    } else {
      j <- inner_join(tot, select(oob, response = class, n_true), by = "response")
      list(
        ok = nrow(j) == 3 && all(j$n == j$n_true),
        fail_as = "warn",
        detail = paste0(
          paste(sprintf("%s %s/%s", j$response, j$n_true, j$n), collapse = "; "),
          "; output predates the never-OOB count (rerun pl2_predict.R), so a gap may be never-OOB rows"
        )
      )
    }
  }
)

## 4 Invariants ####

run_check(
  "Invariants",
  "I1",
  "No bookkeeping column (dataset, x, y, partition, ...) is a model predictor",
  {
    bad <- intersect(ruler$predictor_names, BOOKKEEPING)
    list(ok = length(bad) == 0, detail = sprintf("%d predictors; offending: %s", length(ruler$predictor_names), if (length(bad)) paste(bad, collapse = ", ") else "none"))
  }
)
run_check(
  "Invariants",
  "I2",
  "The production model's importance table covers exactly the ruler's predictor set",
  {
    a <- importance$variable
    b <- ruler$predictor_names
    list(ok = setequal(a, b), detail = sprintf("only in model: %s; only in ruler: %s",
      paste(c(setdiff(a, b), "-")[1], collapse = ","), paste(c(setdiff(b, a), "-")[1], collapse = ",")))
  }
)
run_check(
  "Invariants",
  "I3",
  "The frame's predictor columns equal the model's predictor set",
  list(
    ok = setequal(predictors, ruler$predictor_names),
    detail = sprintf("frame %d, model %d", length(predictors), length(ruler$predictor_names))
  )
)
run_check(
  "Invariants",
  "I4",
  "DI metric uses dynamic predictors only (no terrain, no paleo)",
  {
    dyn <- weights_tbl |> distinct(feature, dynamic) |> filter(dynamic) |> pull(feature)
    bad <- setdiff(ruler$metric_names, dyn)
    static_named <- grep("^(paleo_|elevation$|slope$)", ruler$metric_names, value = TRUE)
    list(
      ok = length(bad) == 0 && length(static_named) == 0,
      detail = sprintf("%d metric variables; non-dynamic: %s", length(ruler$metric_names),
                       if (length(c(bad, static_named))) paste(unique(c(bad, static_named)), collapse = ", ") else "none")
    )
  }
)
run_check(
  "Invariants",
  "I5",
  "Partition axis and skill-curve axis are both PARTITION_AXIS",
  list(
    ok = identical(profiles$axis_feature, PARTITION_AXIS) && PARTITION_AXIS %in% ruler$predictor_names,
    detail = sprintf("config %s; error profiles %s", PARTITION_AXIS, profiles$axis_feature)
  )
)
run_check(
  "Invariants",
  "I6",
  "The skill curves used the frozen ruler (same normalisation constant)",
  list(
    ok = isTRUE(all.equal(profiles$ruler_train_avg_dist, ruler$train_avg_dist)),
    detail = sprintf("ruler %.6f; error profiles %.6f", ruler$train_avg_dist, profiles$ruler_train_avg_dist)
  )
)
run_check(
  "Invariants",
  "I7",
  "Response classes are exactly RESPONSE_LEVELS, all present, in frame and CV predictions",
  {
    a <- sort(unique(frame$response))
    b <- sort(unique(cvp$response))
    pc <- grep("^prob_", names(cvp), value = TRUE)
    list(
      ok = setequal(a, RESPONSE_LEVELS) && setequal(b, RESPONSE_LEVELS) &&
        identical(pc, paste0("prob_", RESPONSE_LEVELS)),
      detail = sprintf("frame {%s}; prob columns {%s}", paste(a, collapse = ","), paste(pc, collapse = ","))
    )
  }
)
run_check(
  "Invariants",
  "I8",
  "No missing predictor values in the current frame",
  {
    na <- colSums(is.na(frame[predictors]))
    list(ok = all(na == 0), detail = if (all(na == 0)) "0 NA" else paste(sprintf("%s %d", names(na)[na > 0], na[na > 0]), collapse = "; "))
  }
)
run_check(
  "Invariants",
  "I9",
  "No missing predictor values in the future rows of the frame",
  {
    na <- colSums(is.na(frame_future[predictors]))
    list(ok = all(na == 0), detail = if (all(na == 0)) sprintf("0 NA in %s rows", fmt(nrow(frame_future))) else paste(sprintf("%s %d", names(na)[na > 0], na[na > 0]), collapse = "; "))
  },
  fail_as = "warn"
)
run_check(
  "Invariants",
  "I10",
  "No CHELSA sentinel survives (values below MAX_PLAUSIBLE), current and future",
  {
    v <- names(MAX_PLAUSIBLE)
    mx <- sapply(v, function(k) max(frame_all[[k]], na.rm = TRUE))
    list(ok = all(mx < MAX_PLAUSIBLE[v]), detail = paste(sprintf("max %s = %s", v, fmt(round(mx))), collapse = "; "))
  }
)
run_check(
  "Invariants",
  "I11",
  "One row per 250 m cell per block (no cell is both presence and absence)",
  {
    d <- frame |> count(dataset, x, y) |> filter(n > 1)
    list(ok = nrow(d) == 0, detail = sprintf("%d duplicated cells", nrow(d)))
  }
)
run_check(
  "Invariants",
  "I12",
  "Every training row passes the land-use / water screen",
  {
    keep <- landuse_screen_keep(
      frame[, c("x", "y")],
      screen_path = out("pl0/landuse_screen_250m.tif"),
      verbose = FALSE
    )
    list(ok = all(keep), detail = sprintf("%s of %s rows fail", fmt(sum(!keep)), fmt(length(keep))))
  }
)
run_check(
  "Invariants",
  "I13",
  "No EU absence lies in the exclusion mask M",
  {
    eu_abs <- filter(frame, dataset == "EU", response != "bog")
    m <- terra::extract(rast(out("pl0/eu_exclusion_mask_250m.tif")), as.matrix(eu_abs[, c("x", "y")]))[, 1]
    list(ok = all(!is.na(m) & m == 0), detail = sprintf("%d in M, %d off the mask grid", sum(m == 1, na.rm = TRUE), sum(is.na(m))))
  }
)

# Physically plausible predictor values. TraCE21k stores bio01 in Kelvin, where a 0 is a
# fill value standing in for "no ice-free period", not a climate (spec diff P1); because it
# fell on absences far more than on bogs it acted as a label proxy. Since c67fd8b the
# paleo_bio01_* predictors are written in degC (pl0_prepareCHELSATrace.R), so such a fill
# now shows as about -273, and a column left in Kelvin as about +270. The *_mean summaries
# must lie in a terrestrial degC range; the *_sum ones scale with the slice count and are
# covered through their means.
run_check(
  "Invariants",
  "I13b",
  "Palaeo temperature means are physically plausible (bio01 in degC, -100 to 60)",
  {
    v <- grep("^paleo_bio01_mean_", predictors, value = TRUE)
    bad <- frame |>
      mutate(implausible = if_any(all_of(v), ~ .x < -100 | .x > 60)) |>
      group_by(dataset, response) |>
      summarise(share = mean(implausible), .groups = "drop")
    list(
      ok = length(v) > 0 && all(bad$share == 0),
      detail = paste(sprintf("%s %s %.1f%%", bad$dataset, bad$response, 100 * bad$share), collapse = "; ")
    )
  }
)

# Partition rule (partition_by_presence_sorting in R/functions.R): bog rows sorted on the
# axis and split into k equal groups; every other row assigned by midpoint cuts between
# adjacent groups' bog extremes, the end intervals open.
bog_part <- part |>
  filter(response == "bog") |>
  group_by(partition) |>
  summarise(n = n(), lo = min(.data[[PARTITION_AXIS]]), hi = max(.data[[PARTITION_AXIS]]), .groups = "drop") |>
  arrange(partition)
run_check(
  "Invariants",
  "I14",
  "Partitions hold equal numbers of bog rows (differ by at most 1)",
  list(ok = diff(range(bog_part$n)) <= 1, detail = paste(bog_part$n, collapse = " / "))
)
run_check(
  "Invariants",
  "I15",
  "Bog rows are ordered along the axis across partitions",
  list(
    ok = all(head(bog_part$hi, -1) <= tail(bog_part$lo, -1)),
    detail = paste(sprintf("%.2f-%.2f", bog_part$lo, bog_part$hi), collapse = " | ")
  )
)
run_check(
  "Invariants",
  "I16",
  "Non-bog rows fall in the partition their axis value implies (midpoint cuts)",
  {
    cuts <- (head(bog_part$hi, -1) + tail(bog_part$lo, -1)) / 2
    nb <- filter(part, response != "bog")
    implied <- bog_part$partition[findInterval(nb[[PARTITION_AXIS]], cuts) + 1L]
    list(ok = all(implied == nb$partition), detail = sprintf("%s of %s misassigned; cuts %s", fmt(sum(implied != nb$partition)), fmt(nrow(nb)), paste(round(cuts, 3), collapse = ", ")))
  }
)
run_check(
  "Invariants",
  "I17",
  "CV class probabilities sum to 1",
  {
    s <- cvp$prob_nonpeat + cvp$prob_otherpeat + cvp$prob_bog
    list(ok = max(abs(s - 1)) < 1e-6, detail = sprintf("max |sum - 1| = %.2g", max(abs(s - 1))))
  }
)
run_check(
  "Invariants",
  "I18",
  "CV predicted class is the argmax of the class probabilities",
  {
    pm <- as.matrix(cvp[paste0("prob_", RESPONSE_LEVELS)])
    mx <- apply(pm, 1, max)
    tie <- rowSums(pm == mx) > 1
    am <- RESPONSE_LEVELS[max.col(pm, ties.method = "first")]
    bad <- !tie & am != cvp$pred_class
    list(ok = !any(bad), detail = sprintf("%s mismatches; %s rows with tied maxima not judged", fmt(sum(bad)), fmt(sum(tie))))
  }
)
run_check(
  "Invariants",
  "I19",
  "Each test row is predicted once per CV fold",
  {
    d <- cvp |> count(arm, train_partition, test_partition, dataset, x, y) |> filter(n > 1)
    list(ok = nrow(d) == 0, detail = sprintf("%d duplicated fold x cell rows", nrow(d)))
  }
)
run_check(
  "Invariants",
  "I20",
  "CV test rows sit in the test partition, never in the training partition(s)",
  {
    j <- cvp |>
      filter(arm %in% c("pairwise", "cumulative")) |>
      left_join(distinct(part, dataset, x, y, partition), by = c("dataset", "x", "y"))
    # "3" (pairwise) or "1..3" (cumulative): first and last training partition.
    lo <- as.integer(sub("\\.\\..*$", "", j$train_partition))
    hi <- as.integer(sub("^.*\\.\\.", "", j$train_partition))
    list(ok = all(j$partition == j$test_partition) && !any(j$partition >= lo & j$partition <= hi),
         detail = sprintf("%s pairwise and cumulative rows checked", fmt(nrow(j))))
  }
)

run_check(
  "Invariants",
  "I20b",
  "Truncation CV test rows lie at or above the threshold their forest was trained below",
  {
    j <- cvp |>
      filter(arm == "truncation") |>
      left_join(distinct(part, dataset, x, y, bio10), by = c("dataset", "x", "y"))
    t <- as.numeric(sub("^below-", "", j$train_partition))
    list(ok = nrow(j) > 0 && all(j$bio10 >= t),
         detail = sprintf("%s truncation rows checked", fmt(nrow(j))))
  }
)

# Projection rasters: probability layers, checked on a regular sample of cells.
pred_files <- c(
  current_and_primary = "pl2/rf_local_pred_brf.tif",
  mild = "pl2/rf_local_pred_brf_ssp126.tif"
)
ref_grid <- rast(out("pl2/scenario_future.tif"))
for (nm in names(pred_files)) {
  f <- pred_files[[nm]]
  run_check(
    "Invariants",
    paste0("I21-", nm),
    sprintf("%s: EPSG:3035, 250 m, on the scenario grid; layers in RESPONSE_LEVELS order", basename(f)),
    {
      r <- rast(out(f))
      lv <- sub("^.*_", "", names(r))
      ok_order <- all(matrix(lv, nrow = 3) == RESPONSE_LEVELS)
      ok_geom <- isTRUE(compareGeom(r, ref_grid, stopOnError = FALSE))
      list(
        ok = crs(r, describe = TRUE)$code == "3035" && all(res(r) == 250) && ok_geom && ok_order,
        detail = sprintf("layers %s", paste(names(r), collapse = ","))
      )
    }
  )
  run_check(
    "Invariants",
    paste0("I22-", nm),
    sprintf("%s: class probabilities sum to 1 (regular sample of cells)", basename(f)),
    {
      r <- rast(out(f))
      smp <- spatSample(r, 1e6, method = "regular", na.rm = TRUE)
      groups <- split(names(r), ceiling(seq_along(names(r)) / 3))
      dev <- max(sapply(groups, function(g) max(abs(rowSums(smp[g]) - 1))))
      list(ok = dev < 1e-4, detail = sprintf("%s cells; max |sum - 1| = %.2g", fmt(nrow(smp)), dev))
    }
  )
  run_check(
    "Invariants",
    paste0("I23-", nm),
    sprintf("%s: every predicted cell passes the land-use screen (regular sample; spec diff J2)", basename(f)),
    {
      r <- rast(out(f))[[1]]
      smp <- spatSample(r, 1e5, method = "regular", na.rm = TRUE, xy = TRUE)
      keep <- landuse_screen_keep(
        smp, screen_path = out("pl0/landuse_screen_250m.tif"), verbose = FALSE
      )
      list(ok = all(keep), detail = sprintf("%s of %s sampled cells fail the screen",
                                             fmt(sum(!keep)), fmt(length(keep))))
    }
  )
}

# Skill is computed within one model and then aggregated, never over rows pooled from
# several models (plan_skillRevision.md). Synthetic, so it needs no output.
source(file.path(code_root, "tools/check_skill_aggregation.R"))
run_check(
  "Invariants",
  "I24",
  "Skill metrics refuse rows pooled from several models; two chance-level models aggregate to chance",
  {
    res <- check_skill_aggregation()
    list(ok = TRUE, detail = sprintf("pooled AUC %.2f; per-model aggregate AUC %.2f",
                                     res$pooled_auc, res$aggregate$auc_bog))
  }
)

## 4b Skill, re-derived independently ####

# plan_skillRevision.md section 4.4. The skill numbers the map and the manuscript read are
# recomputed here from predictions_cv_topfeature.csv in a few lines of base R, without
# R/functions.R (AUC through wilcox.test, a different code path from calculate_ovr_auc()),
# as the VI ruler is cross-checked with a second implementation. Each model's skill is
# computed within the model and then averaged; nothing is pooled across models.
auc_w <- function(score, pos) {
  if (sum(pos) == 0 || sum(!pos) == 0) return(NA_real_)
  unname(suppressWarnings(wilcox.test(score[pos], score[!pos], exact = FALSE)$statistic)) /
    (as.numeric(sum(pos)) * sum(!pos))
}
skill_rows <- function(d) c(
  recall_bog = mean(d$pred_class[d$response == "bog"] == "bog"),
  fpr_bog = mean(d$pred_class[d$response != "bog"] == "bog"),
  auc_bog = auc_w(d$prob_bog, d$response == "bog")
)

run_check(
  "Invariants",
  "I25",
  "The map's skill curve, re-derived per model in base R, equals error_profiles_by_bin.csv",
  {
    stopifnot(profiles$offset_ref %in% c("median", "edge"))
    cv <- cvp[cvp$arm == profiles$cv_arm, ]
    cv <- merge(cv, distinct(part, dataset, x, y, bio10), by = c("dataset", "x", "y"))
    stopifnot(nrow(cv) == sum(cvp$arm == profiles$cv_arm))
    bog_b <- part$bio10[part$response == "bog"]
    bog_p <- part$partition[part$response == "bog"]
    ref_of <- function(lbl) {
      b <- if (grepl("^below-", lbl)) {
        bog_b[bog_b < as.numeric(sub("^below-", "", lbl))]
      } else {
        tr <- if (grepl("^all-but-", lbl)) setdiff(unique(bog_p), as.integer(sub("all-but-", "", lbl)))
              else if (grepl("..", lbl, fixed = TRUE)) do.call(seq, as.list(as.integer(strsplit(lbl, "..", fixed = TRUE)[[1]])))
              else as.integer(lbl)
        bog_b[bog_p %in% tr]
      }
      if (profiles$offset_ref == "edge") max(b) else median(b)
    }
    refs <- vapply(unique(cv$train_partition), ref_of, numeric(1))
    cv$bin <- cut(cv$bio10 - refs[cv$train_partition], profiles$breaks,
                  labels = FALSE, include.lowest = TRUE, right = FALSE)
    per <- do.call(rbind, lapply(split(cv, list(cv$train_partition, cv$bin), drop = TRUE), function(d) {
      data.frame(model = d$train_partition[1], bin = d$bin[1],
                 n_pos = sum(d$response == "bog"), n_neg = sum(d$response != "bog"),
                 t(skill_rows(d)))
    }))
    # Entry per metric: recall needs min_pos raised-bog rows, FPR min_neg others, AUC both.
    pos <- per$n_pos >= profiles$min_pos
    neg <- per$n_neg >= profiles$min_neg
    one <- function(v, keep) {
      a <- tapply(ifelse(keep, v, NA), per$bin, function(z) if (all(is.na(z))) NA else mean(z, na.rm = TRUE))
      a[as.character(sort(unique(per$bin)))]
    }
    agg <- data.frame(bin = sort(unique(per$bin)), recall_bog = one(per$recall_bog, pos),
                      fpr_bog = one(per$fpr_bog, neg), auc_bog = one(per$auc_bog, pos & neg))
    ref <- read_csv(out("pl2/error_profiles_by_bin.csv"), show_col_types = FALSE)
    m <- merge(agg, ref, by = "bin", suffixes = c("", ".pipe"))
    d <- c(m$recall_bog - m$recall_bog.pipe, m$fpr_bog - m$fpr_bog.pipe, m$auc_bog - m$auc_bog.pipe)
    na_match <- identical(is.na(m$recall_bog), is.na(m$recall_bog.pipe)) &&
      identical(is.na(m$fpr_bog), is.na(m$fpr_bog.pipe)) && identical(is.na(m$auc_bog), is.na(m$auc_bog.pipe))
    dev <- max(abs(d), na.rm = TRUE)
    list(ok = nrow(m) == nrow(ref) && na_match && dev < 1e-9,
         detail = sprintf("%d bins (%s arm, %s offset); estimates in the same bins: %s; max |difference| %.1e",
                          nrow(ref), profiles$cv_arm, profiles$offset_ref, na_match, dev))
  }
)

run_check(
  "Invariants",
  "I27",
  "The inside-range value (interior LOPO folds), re-derived per model in base R, equals error_profiles.rds",
  {
    ins <- cvp[paste(cvp$arm, cvp$train_partition, sep = ":") %in% profiles$inside_models, ]
    per <- do.call(rbind, lapply(split(ins, ins$train_partition), function(d) data.frame(t(skill_rows(d)))))
    got <- colMeans(per)
    want <- unlist(profiles$inside[c("recall_bog", "fpr_bog", "auc_bog")])
    dev <- max(abs(got - want))
    list(ok = length(profiles$inside_models) >= 2 && nrow(per) == length(profiles$inside_models) && dev < 1e-9,
         detail = sprintf("%s; recall %.3f, FPR %.3f, AUC %.3f; max |difference| %.1e",
                          paste(profiles$inside_models, collapse = ", "), got[1], got[2], got[3], dev))
  }
)

run_check(
  "Invariants",
  "I26",
  "Table 3 raised-bog recall, FPR and AUC (all rows), re-derived per fold in base R, equal ms/tables/tbl_cv.csv",
  {
    tbl <- read_csv(file.path(code_root, "ms/tables/tbl_cv.csv"), show_col_types = FALSE)
    tbl <- tbl[tbl$slice == "all", ]
    folds <- split(cvp, list(cvp$arm, cvp$train_partition, cvp$test_partition), drop = TRUE)
    per <- do.call(rbind, lapply(folds, function(d) data.frame(arm = d$arm[1], t(skill_rows(d)))))
    agg <- aggregate(cbind(recall_bog, fpr_bog, auc_bog) ~ arm, data = per,
                     FUN = function(v) mean(v, na.rm = TRUE), na.action = na.pass)
    m <- merge(agg, tbl, by = "arm", suffixes = c("", ".tbl"))
    # tbl_cv is rounded to 3 decimals.
    dev <- max(abs(c(m$recall_bog - m$recall_bog.tbl, m$fpr_bog - m$fpr_bog.tbl,
                     m$auc_bog - m$auc_bog.tbl)), na.rm = TRUE)
    list(ok = setequal(m$arm, unique(cvp$arm)) && dev <= 0.0005 + 1e-9,
         detail = sprintf("arms %s; max |difference| %.4f (table rounded to 3 dp)",
                          paste(sort(m$arm), collapse = ", "), dev))
  }
)

## 5 Distributions ####

summ <- function(v) {
  q <- quantile(v, c(0, 0.05, 0.5, 0.95, 1), na.rm = TRUE)
  sprintf("%s [%s, %s]", signif(q[3], 3), signif(q[2], 3), signif(q[4], 3))
}
dist_groups <- bind_rows(
  frame |> mutate(group = paste(dataset, response)),
  frame_future |> filter(dataset == "NO") |> mutate(group = "NO future (all cells)")
)
group_order <- c(paste(rep(c("NO", "EU"), each = 3), RESPONSE_LEVELS), "NO future (all cells)")
distributions <- dist_groups |>
  select(group, all_of(predictors)) |>
  pivot_longer(-group, names_to = "predictor") |>
  group_by(predictor, group) |>
  summarise(v = summ(value), .groups = "drop") |>
  mutate(group = factor(group, levels = group_order)) |>
  arrange(group) |>
  pivot_wider(names_from = group, values_from = v) |>
  mutate(
    metric = predictor %in% ruler$metric_names,
    predictor = factor(predictor, levels = predictors)
  ) |>
  arrange(predictor)

na_counts <- frame_all |>
  group_by(scenario, dataset) |>
  summarise(across(all_of(predictors), ~ sum(is.na(.x))), rows = n(), .groups = "drop") |>
  pivot_longer(all_of(predictors), names_to = "predictor", values_to = "n_na") |>
  filter(n_na > 0)

axis_by_partition <- part |>
  group_by(partition, response) |>
  summarise(
    n = n(),
    min = min(.data[[PARTITION_AXIS]]),
    median = median(.data[[PARTITION_AXIS]]),
    max = max(.data[[PARTITION_AXIS]]),
    .groups = "drop"
  )

weight_mass <- read_csv(out("pl2/ruler_weight_mass.csv"), show_col_types = FALSE)

## 6 Manuscript tie ####

ms_path <- file.path(code_root, "ms/ms.qmd")

# Numbers typed into the prose. A number in the manuscript text that is not inline R is
# not read from the pipeline and will not follow it when it changes. The prose is ms.qmd
# outside YAML, code chunks, headings, HTML comments and drafting notes (a paragraph
# opening with TODO). Labels that merely contain digits are blanked first: inline code,
# citations (bracketed, narrative and TODO placeholders), DOIs and URLs, cross-references
# and attributes, years and year ranges, SSP codes, software versions, and names with a
# digit attached (bio10, S1, EPSG:3035, EU-27, Q11, TraCE21k, CO~2~). Blanking replaces
# text by as many spaces, so a position in the stripped line is a position in the
# original, and the numbers left can be marked in place.
#
# Each number left is traced, first match wins. (The spec diff's stated-parameter table,
# review/ms_parameters.csv, used to be a first tier here and fed checks M1/M1b; it was
# retired because it is a one-off record whose line numbers go stale as ms.qmd is edited.)
#   registry   a value in output/pipeline_settings.csv (not for whole numbers up to 10,
#              which would match by accident)
#   cited      the sentence carries a citation, so the number is probably the source's
#   typed      none of these: a result or a constant typed by hand, to review
ms_lines <- readLines(ms_path, warn = FALSE, encoding = "UTF-8")
n_ms <- length(ms_lines)
yaml_end <- which(ms_lines == "---")[2]
fence <- grepl("^```", ms_lines)
blank_line <- !nzchar(trimws(ms_lines))
para <- cumsum(blank_line)
note_start <- grepl("^TODO", ms_lines) & c(TRUE, blank_line[-n_ms])
prose <- ms_lines
prose[seq_len(n_ms) <= yaml_end | (cumsum(fence) %% 2 == 1) | fence |
  grepl("^#+ ", ms_lines) | para %in% para[note_start]] <- ""

blank_span <- function(s, from, to) {
  substr(s, from, to) <- strrep(" ", to - from + 1)
  s
}
# HTML comments, which may span lines.
in_comment <- FALSE
for (i in seq_len(n_ms)) {
  s <- prose[i]
  pos <- 1
  repeat {
    rest <- substring(s, pos)
    if (in_comment) {
      e <- regexpr("-->", rest, fixed = TRUE)
      if (e < 0) {
        if (nzchar(rest)) s <- blank_span(s, pos, nchar(s))
        break
      }
      s <- blank_span(s, pos, pos + e + 1)
      pos <- pos + e + 2
      in_comment <- FALSE
    } else {
      b <- regexpr("<!--", rest, fixed = TRUE)
      if (b < 0) break
      pos <- pos + b - 1
      in_comment <- TRUE
    }
  }
  prose[i] <- s
}

blank <- function(s, pattern) {
  m <- gregexpr(pattern, s, perl = TRUE)
  regmatches(s, m) <- lapply(regmatches(s, m), function(x) strrep(" ", nchar(x)))
  s
}
YEAR <- "(?:1[89][0-9]{2}|20[0-9]{2}|2100)"
LABEL_PATTERNS <- c(
  "`[^`]*`", # inline R and inline code
  "\\[TODO[^]]*\\]", # citation placeholders
  "\\[[^]]*@[^]]*\\]", # bracketed citations
  "-?@[A-Za-z][A-Za-z0-9_:.#$%&+?<>~/-]*[A-Za-z0-9_]", # narrative citations, cross-references
  "(?i)\\bdoi:\\s*\\S+|\\b10\\.[0-9]{4,}/\\S+|https?://\\S+",
  "\\{[^}]*\\}", # attributes: {#fig-x}, {.class}
  "(?<=\\])\\([^)]*\\)", # link and image targets
  "\\b(?:SSP|ssp)[0-9.-]*[0-9]", # SSP1-2.6
  paste0("\\b", YEAR, "(?:[-–]+", YEAR, ")?\\b"), # years and year ranges
  "\\b[0-9]+\\.[0-9]+\\.[0-9x]+\\b", # software versions
  "\\b[A-Za-z]+[-:]?[0-9][A-Za-z0-9.]*", # names with a digit attached
  "[~^]-?[0-9]+[~^]", # sub- and superscripts: CO~2~, km^2^
  "\\b[0-9]+(?:st|nd|rd|th)\\b", # ordinals: the 10th percentile
  "\\b(?:[0-9]+[-\u2013]+)?[0-9]+%(?= (?:[a-z-]+ )?(?:intervals?|range|region))", # 5--95% range, 95% intervals
  "^\\s*[0-9]+\\. " # numbered-list markers
)
stripped <- prose
for (p in LABEL_PATTERNS) stripped <- blank(stripped, p)

num_values <- function(x) {
  x <- gsub("(?<=[0-9]),(?=[0-9]{3})", "", x, perl = TRUE)
  as.numeric(unlist(regmatches(x, gregexpr("[0-9]+(?:\\.[0-9]+)?(?:e[+-]?[0-9]+)?", x, perl = TRUE))))
}
registry_numbers <- unique(num_values(settings$value))
registry_numbers <- registry_numbers[!(registry_numbers <= 10 & registry_numbers == round(registry_numbers))]
cited <- grepl("@(?!(fig|tbl|sec|eq)-)[A-Za-z]|\\[TODO cite", ms_lines, perl = TRUE)
trace_number <- function(line, value) {
  if (any(abs(registry_numbers - value) < 1e-9)) return("registry")
  if (cited[line]) return("cited")
  "typed"
}

NUMBER <- "[0-9](?:[0-9,.]*[0-9])?%?"
hits <- gregexpr(NUMBER, stripped, perl = TRUE)
ms_numbers <- tibble(
  line = rep(seq_len(n_ms), lengths(hits)),
  start = unlist(hits),
  len = unlist(lapply(hits, attr, "match.length"))
) |>
  filter(start > 0) |>
  mutate(
    number = substr(stripped[line], start, start + len - 1),
    value = vapply(number, function(x) num_values(x)[1], numeric(1), USE.NAMES = FALSE),
    traced = mapply(trace_number, line, value, USE.NAMES = FALSE)
  )

# The line as it reads, with untraced numbers in bold (markdown) and inline R shortened.
mark_line <- function(line, start, len, typed) {
  s <- ms_lines[line[1]]
  for (k in order(start, decreasing = TRUE)) {
    if (!typed[k]) next
    e <- start[k] + len[k] - 1
    s <- paste0(substr(s, 1, start[k] - 1), "**", substr(s, start[k], e), "**", substring(s, e + 1))
  }
  s <- gsub("`r [^`]*`", "`r`", s)
  s <- gsub("^!\\[", "[", s) # a figure caption, not the image
  s <- gsub("\\]\\([^)]*\\)(\\{[^}]*\\})?", "]", s)
  trimws(s)
}
typed_numbers <- ms_numbers |>
  group_by(line) |>
  summarise(
    n_typed = sum(traced == "typed"),
    text = mark_line(line, start, len, traced == "typed"),
    traced = paste(sprintf("%s: %s", number, traced)[traced != "typed"], collapse = "; "),
    .groups = "drop"
  )
run_check(
  "Manuscript",
  "M2",
  "Numbers typed into the prose and not traced to the registry or a citation",
  list(
    ok = sum(typed_numbers$n_typed) == 0,
    detail = sprintf("%d numbers on %d lines (listed in section 6)",
                     sum(typed_numbers$n_typed), sum(typed_numbers$n_typed > 0))
  ),
  fail_as = "warn"
)

## 7 Change since the previous run ####

# The summary tables against their copies in output/_previous/. Rows are matched on a key,
# not by position, so a table re-sorted between runs does not show as changed. The key is
# the text columns, in order, until they identify every row of both copies, then
# whole-number columns (a bin, a partition) if the text alone does not. A text column in
# only one copy means the table was restructured and its rows are not matched; nor are
# those of a table with no key, unless the row count is unchanged (then by position).
# A numeric cell has changed when it moved by more than 1e-9 of the column's largest
# absolute value, and changes are ranked on that same scale, so a statistic that moves
# from 0 to 1e-6 ranks below a recall that moves by 0.1.
row_key <- function(a, b) {
  is_text <- function(df) names(df)[vapply(df, is.character, logical(1))]
  if (!setequal(is_text(a), is_text(b))) return(NULL)
  whole <- names(b)[vapply(names(b), function(k) {
    k %in% names(a) && is.numeric(b[[k]]) && is.numeric(a[[k]]) &&
      all(c(a[[k]], b[[k]]) == round(c(a[[k]], b[[k]])), na.rm = TRUE)
  }, logical(1))]
  key <- character(0)
  for (k in c(is_text(b), whole)) {
    key <- c(key, k)
    if (!anyDuplicated(a[key]) && !anyDuplicated(b[key])) return(key)
  }
  NULL
}
fmt_val <- function(v) ifelse(is.na(v), NA_character_, prettyNum(signif(v, 4), big.mark = ","))
no_changes <- tibble(kind = character(), key = character(), column = character(),
                     previous = character(), now = character(), change_pct = numeric(), rel = numeric())

compare_summary <- function(f) {
  row <- tibble(file = f, status = NA_character_, rows = NA_integer_, added = NA_integer_,
                removed = NA_integer_, cells_changed = NA_integer_, columns = "", largest = "")
  now_path <- file.path(data_root, f)
  prev_path <- out("_previous", basename(f))
  if (!file.exists(now_path)) return(list(summary = mutate(row, status = "missing"), changes = no_changes))
  b <- read.csv(now_path, stringsAsFactors = FALSE, check.names = FALSE)
  row$rows <- nrow(b)
  if (!file.exists(prev_path)) return(list(summary = mutate(row, status = "no previous copy"), changes = no_changes))
  a <- read.csv(prev_path, stringsAsFactors = FALSE, check.names = FALSE)
  row$columns <- paste(c(
    if (length(setdiff(names(b), names(a)))) paste("new:", paste(setdiff(names(b), names(a)), collapse = ", ")),
    if (length(setdiff(names(a), names(b)))) paste("gone:", paste(setdiff(names(a), names(b)), collapse = ", "))
  ), collapse = "; ")
  key <- row_key(a, b)
  if (is.null(key)) {
    text_a <- names(a)[vapply(a, is.character, logical(1))]
    text_b <- names(b)[vapply(b, is.character, logical(1))]
    if (!setequal(text_a, text_b) || nrow(a) != nrow(b)) {
      why <- if (!setequal(text_a, text_b)) "the text columns differ, so rows cannot be matched" else "no columns identify the rows of both copies"
      return(list(
        summary = mutate(row, status = "not comparable", largest = sprintf("%d rows -> %d; %s", nrow(a), nrow(b), why)),
        changes = no_changes
      ))
    }
    a$row <- b$row <- paste("row", seq_len(nrow(b)))
    key <- "row"
  }
  ka <- do.call(paste, c(a[key], sep = " / "))
  kb <- do.call(paste, c(b[key], sep = " / "))
  ia <- match(kb, ka)
  m <- !is.na(ia)
  cell_changes <- lapply(setdiff(intersect(names(b), names(a)), key), function(k) {
    x <- a[[k]][ia[m]]
    y <- b[[k]][m]
    if (is.numeric(x) && is.numeric(y)) {
      scale <- max(abs(c(a[[k]], b[[k]])), na.rm = TRUE)
      rel <- if (is.finite(scale) && scale > 0) abs(y - x) / scale else abs(y - x)
      ch <- xor(is.na(x), is.na(y)) | (!is.na(rel) & rel > 1e-9)
      tibble(kind = "changed", key = kb[m], column = k, previous = fmt_val(x), now = fmt_val(y),
             change_pct = 100 * (y - x) / abs(x), rel = rel)[ch, ]
    } else {
      x <- as.character(x)
      y <- as.character(y)
      ch <- xor(is.na(x), is.na(y)) | (!is.na(x) & !is.na(y) & x != y)
      tibble(kind = "changed", key = kb[m], column = k, previous = x, now = y,
             change_pct = NA_real_, rel = 1)[ch, ]
    }
  })
  changes <- bind_rows(
    no_changes,
    tibble(kind = "row added", key = kb[!kb %in% ka]),
    tibble(kind = "row removed", key = ka[!ka %in% kb]),
    cell_changes
  )
  n_cells <- sum(changes$kind == "changed")
  top <- filter(changes, kind == "changed") |> arrange(desc(rel)) |> head(1)
  row <- mutate(
    row,
    added = sum(changes$kind == "row added"),
    removed = sum(changes$kind == "row removed"),
    cells_changed = n_cells,
    status = if (n_cells + added + removed == 0 && !nzchar(columns)) "unchanged" else "changed",
    largest = if (nrow(top)) {
      sprintf("%s [%s]: %s -> %s%s", top$column, top$key, top$previous, top$now,
              if (is.finite(top$change_pct)) sprintf(" (%+.3g%%)", top$change_pct) else "")
    } else ""
  )
  list(summary = row, changes = changes)
}

previous_compared <- lapply(SUMMARY_FILES, compare_summary)
previous_diff <- bind_rows(lapply(previous_compared, `[[`, "summary"))
# The largest changes of each file: rows added or removed first, then cells by relative change.
PREVIOUS_CHANGES_SHOWN <- 8
previous_changes <- bind_rows(lapply(previous_compared, function(x) {
  x$changes |>
    mutate(file = x$summary$file) |>
    arrange(kind != "row added", kind != "row removed", desc(rel)) |>
    head(PREVIOUS_CHANGES_SHOWN)
}))

## Run standalone ####

if (sys.nframe() == 0) {
  print(checks, n = Inf, width = 200)
  quit(status = if (any(checks$status %in% c("fail", "error"))) 1 else 0)
}
