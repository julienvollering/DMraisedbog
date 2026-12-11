# Knit one or more pipeline scripts outside RUNALL, leaving the same trace ####

# Usage, from the repository root (or a worktree's root):
#   Rscript --vanilla tools/knit_one.R R/pl2_calibrationCheck.R [R/another.R ...]
#
# Each script is knitted to output/logs/<script>.html and gets a row in
# output/run_manifest.csv, exactly as under R/RUNALL.R, so a single-script rerun is
# never left without a log (the 2026-12-09 pl2_calibrationCheck.R rerun was). Scripts
# run in the order given and the run stops at the first failure. Downstream scripts are
# not rerun: list them too if their inputs changed.

source("tools/run_log.R")

scripts <- commandArgs(trailingOnly = TRUE)
if (length(scripts) == 0) {
  stop("Usage: Rscript --vanilla tools/knit_one.R R/<script>.R [R/<script>.R ...]")
}
missing <- scripts[!file.exists(scripts)]
if (length(missing) > 0) stop("Not found: ", paste(missing, collapse = ", "))

# A script that RUNALL does not list is not part of the analysis (CLAUDE.md); knit it if
# asked, but say so.
runall_src <- readLines("R/RUNALL.R", warn = FALSE)
listed <- vapply(scripts, function(s) any(grepl(paste0('"', s, '"'), runall_src, fixed = TRUE)), logical(1))
if (any(!listed)) {
  warning("Not listed in R/RUNALL.R: ", paste(scripts[!listed], collapse = ", "))
}

run_id <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
run_git <- git_state()
cat(
  "knit_one run ", run_id, " on ", run_git$branch, " @ ", run_git$commit,
  if (isTRUE(run_git$dirty)) " (uncommitted changes)" else "", "\n",
  sep = ""
)

for (script in scripts) {
  t0 <- Sys.time()
  cat("Executing:", script, format(t0, "%H:%M:%S"), "\n")
  err <- knit_script(script)
  t1 <- Sys.time()
  record_run(script, t0, t1, if (is.null(err)) "ok" else "error", run_id, run_git)
  if (!is.null(err)) {
    stop("Script execution failed at: ", script, "\n", conditionMessage(err))
  }
  cat("✓ Completed:", script, "->", file.path(LOG_DIR, sub("[.]R$", ".html", basename(script))), "\n")
}
