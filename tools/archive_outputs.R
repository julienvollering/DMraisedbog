# Move stale pipeline outputs out of the way, reversibly ####

# Usage, from the repository root (or a worktree's root):
#   Rscript --vanilla tools/archive_outputs.R tools/archive_lists/<date>.csv            # dry run
#   Rscript --vanilla tools/archive_outputs.R tools/archive_lists/<date>.csv --move
#   Rscript --vanilla tools/archive_outputs.R tools/archive_lists/<date>.csv --restore [path ...]
#
# The list has one row per file or folder under output/: path (relative to output/), last_writer,
# reason. --move puts each at output/_archive/<date>/<same path> and appends one row per file to
# output/_archive/<date>/LOG.csv with its size, modification time and MD5 checksum. --restore puts
# them (or only the paths named) back. Nothing is ever deleted or overwritten: a move or restore
# whose target exists stops the script before anything is moved.

args <- commandArgs(trailingOnly = TRUE)
stopifnot("Give a list (tools/archive_lists/<date>.csv)" = length(args) >= 1, file.exists(args[1]))
mode <- if ("--move" %in% args) "move" else if ("--restore" %in% args) "restore" else "dry run"
only <- setdiff(args[-1], c("--move", "--restore"))

todo <- read.csv(args[1], stringsAsFactors = FALSE)
stopifnot(all(c("path", "last_writer", "reason") %in% names(todo)), !anyDuplicated(todo$path),
          !grepl("^(/|\\.\\.|_archive)|:", todo$path))
if (length(only) > 0) {
  stopifnot("Path not in the list" = all(only %in% todo$path))
  todo <- todo[todo$path %in% only, ]
}

root <- file.path("output/_archive", sub("\\.csv$", "", basename(args[1])))
log_path <- file.path(root, "LOG.csv")
live <- file.path("output", todo$path)
kept <- file.path(root, todo$path)
from <- if (mode == "restore") kept else live
to <- if (mode == "restore") live else kept

if (any(!file.exists(from))) stop("Not found: ", paste(from[!file.exists(from)], collapse = ", "))
if (any(file.exists(to))) stop("Target exists: ", paste(to[file.exists(to)], collapse = ", "))

# One log row per file, folders expanded.
files <- do.call(rbind, lapply(seq_along(from), function(i) {
  f <- if (dir.exists(from[i])) {
    file.path(todo$path[i], list.files(from[i], recursive = TRUE, all.files = TRUE))
  } else {
    todo$path[i]
  }
  data.frame(path = f, last_writer = todo$last_writer[i], reason = todo$reason[i])
}))
base <- if (mode == "restore") root else "output"
info <- file.info(file.path(base, files$path))
files$size_bytes <- info$size
files$modified <- format(info$mtime, "%Y-%m-%d %H:%M:%S")
cat(sprintf("%s: %d entries, %d files, %.1f MB\n", mode, nrow(todo), nrow(files), sum(info$size) / 1e6))
if (mode == "dry run") {
  print(todo[c("path", "reason")], row.names = FALSE, right = FALSE)
  quit(save = "no")
}

files$md5 <- unname(tools::md5sum(file.path(base, files$path)))
for (d in unique(dirname(to))) dir.create(d, showWarnings = FALSE, recursive = TRUE)
moved <- file.rename(from, to)
if (any(!moved)) stop("Could not move: ", paste(from[!moved], collapse = ", "))
after <- tools::md5sum(file.path(if (mode == "restore") "output" else root, files$path))
stopifnot("Checksum changed in the move" = identical(unname(after), files$md5))

files <- cbind(action = mode, when = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), files)
write.table(files, log_path, sep = ",", row.names = FALSE, append = file.exists(log_path),
            col.names = !file.exists(log_path))
cat("Done, checksums verified. Log:", log_path, "\n")
