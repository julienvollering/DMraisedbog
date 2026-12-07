# P3 check: observed vs design-weighted prevalence in the occupancy grid (triage 2026-12-07).
# Each absence is weighted by available / drawn for its block x class x 1 degree bio10 stratum,
# read from the allocation tables the absence draw wrote (Horvitz-Thompson). Bogs weight 1.
# Run from repo root with Rscript --vanilla.
# Caveats: strata are re-derived from the training bio10, so EU absences stratified on the
# 5 km field (D3) can land in a stratum they were not drawn from; rows whose stratum has no
# draws get no weight and are reported. Weights correct the bio10 stratification only.
suppressMessages({library(dplyr); library(readr); library(tidyr)})

fr <- read_csv("output/pl2/modeling_frame_regional.csv",
               col_select = c(scenario, response, dataset, bio10, gsp), show_col_types = FALSE) |>
  filter(scenario == "current")

alloc <- bind_rows(
  read_csv("output/pl0/eu_absence_allocation.csv", show_col_types = FALSE) |> mutate(dataset = "EU"),
  read_csv("output/pl0/no_absence_allocation.csv", show_col_types = FALSE) |> mutate(dataset = "NO")
)

## Sampling fraction by stratum ####
alloc |>
  filter(drawn > 0) |>
  mutate(share_drawn_pct = signif(100 * drawn / available, 2)) |>
  select(dataset, response, bio10_from, bio10_to, warm, available, drawn, share_drawn_pct) |>
  print(n = Inf)

## Weighted grid ####
w <- alloc |> filter(drawn > 0) |> transmute(dataset, response, stratum, w = available / drawn)
fr <- fr |>
  mutate(stratum = floor(bio10) + 1L) |>
  left_join(w, by = c("dataset", "response", "stratum")) |>
  mutate(w = if_else(response == "bog", 1, w),
         tb = cut(bio10, c(-Inf, 14, 16, 18, Inf), c("<14", "14-16", "16-18", ">18")),
         mb = cut(gsp, c(-Inf, 500, 650, Inf), c("dry", "mid", "wet")))
cat("\nabsences with no stratum weight:", sum(is.na(fr$w)), "of", sum(fr$response != "bog"),
    "(", paste(names(table(fr$dataset[is.na(fr$w)])), table(fr$dataset[is.na(fr$w)]), collapse = ", "), ")\n\n")

grid <- fr |>
  group_by(dataset, mb, tb) |>
  summarise(n = n(), bog = sum(response == "bog"),
            prev_obs_pct = round(100 * bog / n, 2),
            prev_wt_pct = round(100 * bog / sum(w, na.rm = TRUE), 4), .groups = "drop")
print(grid, n = Inf)

cat("\nWet column, ratio 16-18 : >18 (EU only, the only block with both bands)\n")
grid |> filter(dataset == "EU", mb == "wet", tb %in% c("16-18", ">18")) |>
  summarise(observed = prev_obs_pct[tb == "16-18"] / prev_obs_pct[tb == ">18"],
            weighted = prev_wt_pct[tb == "16-18"] / prev_wt_pct[tb == ">18"]) |> print()

## What an area-proportional draw of the same budget would give ####
cat("\nArea-proportional draw, same per-class budget: expected rows above 17 and 18 degrees\n")
alloc |>
  group_by(dataset, response) |>
  mutate(prop = sum(drawn) * available / sum(available)) |>
  summarise(budget = sum(drawn),
            now_gt17 = sum(drawn[bio10_from >= 17]), prop_gt17 = round(sum(prop[bio10_from >= 17])),
            now_gt18 = sum(drawn[bio10_from >= 18]), prop_gt18 = round(sum(prop[bio10_from >= 18])),
            .groups = "drop") |>
  print()
