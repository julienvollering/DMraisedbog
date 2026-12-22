# Run logging shared by R/RUNALL.R and tools/knit_one.R ####

# Every knit of a pipeline script goes through knit_script() and record_run(), whether it
# runs as part of RUNALL or alone, so the two leave the same trace:
#   - the knitted HTML in output/logs/<script>.html, overwritten by the next knit of that
#     script. Only the latest knit of each script is kept; after a partial rerun the folder
#     mixes runs, which is right, because each HTML describes the outputs that script last
#     wrote. A script that fails writes no HTML, so its previous one stays: the manifest's
#     status says which run it belongs to.
#   - one row in output/run_manifest.csv: timings, status, the output files the script
#     wrote, and the branch and commit it ran from.
#
# WHY output/logs/ AND NOT NEXT TO THE SCRIPT. render() writes beside its input by
# default, i.e. into R/ of whichever checkout ran it, and *.html is gitignored. A rerun in
# a worktree therefore lost its logs when the worktree was removed (the 2026-12-09
# spec-diff rerun's). output/ is shared by every worktree (a junction into the main
# checkout) and outlives them.
#
# Paths are relative to the repository root, which is where RUNALL and knit_one.R run.

library(rmarkdown)

LOG_DIR <- "output/logs"
MANIFEST_PATH <- "output/run_manifest.csv"
MANIFEST_COLUMNS <- c(
  "run", "script", "start", "end", "minutes", "status", "n_files", "files",
  "branch", "commit", "dirty"
)

# Branch and commit of the code that ran. `dirty` is TRUE when tracked files had
# uncommitted changes, so the commit alone does not reproduce the run. Untracked and
# ignored files (output/, data/) do not count.
git_state <- function() {
  git <- function(...) {
    out <- tryCatch(
      suppressWarnings(system2("git", c(...), stdout = TRUE, stderr = FALSE)),
      error = function(e) character(0)
    )
    if (!is.null(attr(out, "status"))) character(0) else out
  }
  branch <- git("rev-parse", "--abbrev-ref", "HEAD")
  commit <- git("rev-parse", "--short", "HEAD")
  if (length(commit) == 0) {
    return(list(branch = NA_character_, commit = NA_character_, dirty = NA))
  }
  list(
    branch = branch[1],
    commit = commit[1],
    dirty = length(git("status", "--porcelain", "--untracked-files=no")) > 0
  )
}

# Files under output/, with modification times. The logs, the previous-run snapshot, the
# archive of stale outputs (tools/archive_outputs.R) and the manifest itself are not script
# outputs and are left out.
output_files <- function() {
  f <- list.files("output", recursive = TRUE, full.names = TRUE)
  f <- f[!grepl("^output/(_previous/|_archive/|logs/|run_manifest)", f)]
  data.frame(
    path = sub("^output/", "", f),
    mtime = file.mtime(f),
    stringsAsFactors = FALSE
  )
}

# Manifests written before the branch / commit columns existed get them added, empty, so
# the appended rows line up with the header.
upgrade_manifest <- function(path = MANIFEST_PATH) {
  if (!file.exists(path)) return(invisible(FALSE))
  header <- names(read.csv(path, nrows = 1, check.names = FALSE))
  missing <- setdiff(MANIFEST_COLUMNS, header)
  if (length(missing) == 0) return(invisible(FALSE))
  m <- read.csv(path, stringsAsFactors = FALSE, colClasses = "character")
  for (col in missing) m[[col]] <- ""
  write.csv(m[MANIFEST_COLUMNS], path, row.names = FALSE)
  invisible(TRUE)
}

# One row per script per run: when it started and finished, how long it took, whether it
# succeeded, and every file under output/ whose modification time falls inside that
# window -- which is what the script produced. Appended after every script, so a run that
# crashes still leaves the manifest of everything before the crash.
record_run <- function(script, t0, t1, status, run_id, git = git_state(),
                       path = MANIFEST_PATH) {
  upgrade_manifest(path)
  files <- output_files()
  touched <- files$path[files$mtime >= t0 & files$mtime <= t1]
  row <- data.frame(
    run = run_id,
    script = script,
    start = format(t0, "%Y-%m-%d %H:%M:%S"),
    end = format(t1, "%Y-%m-%d %H:%M:%S"),
    minutes = round(as.numeric(difftime(t1, t0, units = "mins")), 2),
    status = status,
    n_files = length(touched),
    files = paste(touched, collapse = ";"),
    branch = git$branch,
    commit = git$commit,
    dirty = git$dirty,
    stringsAsFactors = FALSE
  )
  new_file <- !file.exists(path)
  write.table(
    row,
    path,
    sep = ",",
    row.names = FALSE,
    col.names = new_file,
    append = !new_file
  )
  cat(sprintf("  %.1f min, %d output files touched\n", row$minutes, row$n_files))
  invisible(row)
}

# Knit one pipeline script to output/logs/<script>.html. Returns NULL on success and the
# error otherwise; the caller decides whether to stop.
#
# Every render() runs in THIS R process, so all the scripts share one tempdir and one
# terra scratch pool. terra only clears its spill files when a session ends, so across a
# full run they accumulate instead of turning over: on 2026-08-21 pl0_collatePredictors.R
# alone reached 15 GB of `spat_*.tif` and filled the disk mid-pipeline. Clearing after
# each script holds the high-water mark at whatever a single script needs rather than the
# sum over all of them. `tmpFiles()` only ever removes terra's own scratch files, and only
# those orphaned by this process -- outputs already written are untouched.
#
# Each script also gets its own environment (`envir = new.env()`). render() defaults to the
# caller's, i.e. the global one, so every script's objects stayed alive to the end of the
# run: on 2026-12-09 the Positron kernel reached 21.5 GB by the last script, most of it
# paged out, and pl2_calibrationCheck.R's 13k-tree fit took 2 h+ instead of 6 min. No
# script reads another's objects (each sources config.R / functions.R and reads output/),
# so dropping the environment after each render frees that script's memory at the gc()
# below.
knit_script <- function(script, log_dir = LOG_DIR) {
  dir.create(log_dir, showWarnings = FALSE, recursive = TRUE)
  tryCatch(
    {
      render(
        script,
        output_format = "html_document",
        output_dir = normalizePath(log_dir),
        knit_root_dir = normalizePath("."),
        envir = new.env()
      )
      NULL
    },
    error = function(e) e,
    finally = {
      # gc() first so SpatRasters left behind by the render environment are finalised
      # and release their files; only then are the scratch files safe to delete.
      gc(verbose = FALSE)
      if (requireNamespace("terra", quietly = TRUE)) {
        terra::tmpFiles(current = TRUE, orphan = TRUE, remove = TRUE)
      }
    }
  )
}
