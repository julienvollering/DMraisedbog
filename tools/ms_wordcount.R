# Body-text word count of ms/ms.qmd per section, against ms/shorten/budget.csv.
# Usage (from the repository root): Rscript --vanilla tools/ms_wordcount.R [ms/ms.qmd]
#
# One counting rule, so numbers are comparable between sessions:
# - body text only: from "# Introduction" up to "# Supporting information"
# - code chunks (``` fences) skipped, so table captions (#| tbl-cap) are not counted
# - figure captions skipped, from the "![" line to the line that closes them
# - markdown pipe tables (lines starting "|") and their ": caption {#tbl-...}" lines skipped
# - an inline R value counts as one word; citations [@...] count as zero
# - HTML comments skipped
# Journals count slightly differently; treat this as a relative gauge, not the editor's number.

options(width = 200)
args <- commandArgs(trailingOnly = TRUE)
qmd <- if (length(args)) args[1] else "ms/ms.qmd"
budget_file <- file.path(dirname(qmd), "shorten", "budget.csv")

lines <- readLines(qmd, encoding = "UTF-8")
start <- grep("^# Introduction", lines)
end <- grep("^# Supporting information", lines) - 1
lines <- lines[start:end]

# drop code chunks and HTML comments
fence <- cumsum(grepl("^```", lines)) %% 2 == 1 | grepl("^```", lines)
text <- paste(ifelse(fence, "", lines), collapse = "\n")
text <- gsub("(?s)<!--.*?-->", "", text, perl = TRUE)
lines <- strsplit(text, "\n")[[1]]
# a figure caption runs from its "![" line to the line that closes it with "](file)",
# over several lines when written one sentence per line
cap_start <- grepl("^!\\[", lines)
cap_end <- grepl("\\]\\([^)]*\\)(\\{[^}]*\\})?\\s*$", lines)
in_cap <- FALSE
for (k in seq_along(lines)) {
  if (cap_start[k]) in_cap <- TRUE
  if (in_cap) {
    done <- cap_end[k]
    lines[k] <- ""
    if (done) in_cap <- FALSE
  }
}

# markdown pipe tables and their captions, like chunk tables and figure captions
lines[grepl("^\\s*\\|", lines) | grepl("^: .*\\{#tbl-[^}]*\\}\\s*$", lines)] <- ""

is_head <- grepl("^#+ ", lines)
section <- cumsum(is_head)
heads <- sub("\\s*\\{.*\\}$", "", lines[is_head])

count_words <- function(x) {
  x <- gsub("`r [^`]*`", "X", x)
  x <- gsub("\\[-?@[^]]*\\]", "", x)
  x <- gsub("[*_`]", "", x)
  w <- unlist(strsplit(x, "\\s+"))
  sum(grepl("[[:alnum:]]", w))
}

counts <- tapply(lines[!is_head], section[!is_head], count_words)
res <- data.frame(section = heads, words = 0L)
res$words[as.integer(names(counts))] <- as.integer(counts)

# Assign each subsection to its top-level part (Introduction / Methods / Results / Discussion)
top <- grepl("^# ", res$section)
res$part <- sub("^# ", "", res$section[top])[cumsum(top)]
res$section <- sub("^#+ ", "", res$section)
res$i <- seq_len(nrow(res))

# budget.csv: part, section, budget. A row whose section equals its part is the
# target for the whole part (subsection budgets plus a reserve).
tot <- aggregate(words ~ part, res, sum)
tot <- tot[order(match(tot$part, res$part)), ]
if (file.exists(budget_file)) {
  budget <- read.csv(budget_file, encoding = "UTF-8", check.names = FALSE)
  res <- merge(res, budget, by = c("part", "section"), all.x = TRUE)
  res$budget[res$part == res$section] <- NA
  res$over <- res$words - res$budget
  pb <- budget[budget$part == budget$section, c("part", "budget")]
  tot <- merge(tot, pb, by = "part", all.x = TRUE)
  tot$over <- tot$words - tot$budget
  tot <- tot[order(match(tot$part, res$part[order(res$i)])), ]
}
res <- res[order(res$i), setdiff(names(res), "i")]

print(res, row.names = FALSE)
cat("\nTotals by part (a part's own row above is only text directly under its heading):\n")
print(tot, row.names = FALSE)
cat("\nBody total:", sum(tot$words), "\n")
