# Work plan: spec-diff fixes

Source: the **Triage** table in `review/specdiff_report.md` (JV's decisions, merged 2026-12-07 in 9771b05).
This file turns the decisions into branches, an order of work and one pipeline rerun.
Finding ids (P1, D1, …) refer to that report; its notes on P1, D1, D3/P2 and P3 hold the details and are not repeated here.

## Principles

- **One full rerun, not several.** P1 already forces a rerun from `pl0_prepareCHELSATrace.R`, which sits upstream of `pl0_collatePredictors.R` and therefore of everything. Every other code fix is merged first, then the pipeline runs once.
- **Code before ms, except where the text does not depend on numbers.** Ms edits that quote counts, shares or skill wait for the rerun; pure wording fixes can go in now.
- **Empty decision cells:** ms fix where possible; code only for defects the ms cannot fix (rule from the Triage header). Applied below as M10, M11, J6 → code; the rest → ms.
- **One task per branch.** Branches that touch the same files are sequenced, not run in parallel (noted per branch).

## Decision: the absence draw (D2 + P3)

Decided by JV on 2026-12-07: **the same number of absences in every 1 °C bio10 stratum, with no warm floor.**
Each class in each block gets its budget split equally across the strata; a stratum with fewer available cells than its share gives all it has, and the shortfall is redistributed equally over the others (water-filling, as now, minus the floor).
- Simpler: `floor_frac` and the warm-stratum threshold go from the code, and "minimum share" from the ms. The ms says: "the same number of absences in every 1 °C stratum, capped by availability, with the shortfall redistributed".
- Keeps the warm edge: equal allocation already over-samples the warm strata relative to area (most of the P3 effect comes from equal allocation, not from the floor), so warm partitions and warm reliability bins keep their rows. Expected warm share for EU non-peat about 29% instead of 38% (D2 finding).
- P3 stays option (a): the occupancy table is design-weighted (available / drawn per block, class and stratum), which works under any allocation rule.
- Not in this plan: option (b) (design weights in the fit) or (d) (sensitivity refit), to test whether the warm edge is a design artefact. They can follow the rerun if wanted.

## Branches

### pl0 code (all merged before the rerun)

| # | branch | findings | scripts | depends on / conflicts |
|---|---|---|---|---|
| 1 | `fix-paleo-icefree` | P1, P4 | `pl0_prepareCHELSATrace.R` | done; standalone run under way, check the 1 km Alpine ages, then merge |
| 2 | `eu-presence-sites` | D1, D10 | `pl0_collateEuropeanRaisedBog.R`, `pl0_rasterizePresenceAbsence.R` (EU part) | — ; start from `review/specdiff/checks/d1_presence_options.R` (expected 766 cells) |
| 3 | `eu-native-extract` | D3, P2 (+ assertion, demote 5 km stack) | `R/functions.R` (`extract_native_predictors`), `pl0_sampleEUabsences.R`, `pl0_collateEuropeanRaisedBog.R` (summaries), `pl0_buildEUdomain.R` (header only) | after 2 (same collate script); path-equivalence assertion joins the phase-2 assertions |
| 4 | `eu-terrain-z10` | D4 | `pl0_buildEUterrain.R` | independent; invalidates `output/pl0/eu_terrain_parts` (rebuild is slow: start it early) |
| 5 | `absence-draw` | D2, D5, D7 | `R/functions.R` (`allocate_across_strata`: drop the warm floor and `floor_frac`; `draw_stratified_absences`: D5 sampling fix), `pl0_labelNorwayBlock.R` (D7 ring), `config.R`/registry (remove `floor_frac` and the warm threshold if registered) | after 3 (both touch `functions.R`) |
| 6 | `ar50-landmask-script` | J6 | new step in `pl0_collatePredictors.R` or its own pl0 script | independent; acceptance test: reproduces `output/ar50_250m_land_EPSG3035.tif` cell for cell before it overwrites it |

### pl2 / figures code (merged before the rerun)

| # | branch | findings | scripts | notes |
|---|---|---|---|---|
| 7 | `ruler-bog-vi` | M3, M11 | `pl2_weightFeaturesDataPartitioning.R`, `pl2_freezeDIRuler.R` | bog-class VI (or `perf.type = "gmean"`); M11 filters the diagnostic to rfsrc in the same file |
| 8 | `cv-cluster-bootstrap` | M1 | `pl2_evaluate.R`, `pl2_fitErrorProfiles.R` | resample the 5 training partitions, not 20 folds |
| 9 | `projection-landuse-screen` | J2 | `pl2_predict.R` (and anything that reads the projection extent: `pl2_calibrationCheck.R`) | apply `landuse_screen_keep` to the projection |
| 10 | `occupancy-design-weights` | P3 (a) | `pl2_exploreOccupancy.R` | per-block design-weighted prevalence, drop the pooled cross-block contrast; port `review/specdiff/checks/p3_design_weighted_prevalence.R` |
| 11 | `code-comments-figures` | M10, M4 | stale comments (list in M10); `ms/make_figures.R` partition axis from the registry `axis_rule` | M4 is make_figures only, no rerun needed |

Branches 7-11 touch disjoint scripts (7/8 both read the ruler but edit different files) and can be done in parallel worktrees.

### The rerun

After 1-11 are merged: one full run of `R/RUNALL.R` from `pl0_prepareCHELSATrace.R`, in its own worktree (it ties up a session for hours).
Before starting: no other `Rscript` running; all of `data/` and `output/` kept on the device (on 2026-12-07, 87.5 GB of `data/` and 2.2 GB of `output/` were still online-only); cached parts invalidated by branches 4 and 6 deleted deliberately, others kept.
After: read `output/audit_digest.html` (expect the P1 and stale-input checks to pass), record the rerun in `notebook.md`, and diff the headline numbers (`diff_summary()`).

### Manuscript (`ms/ms.qmd`, S1/S2 Text)

**Can start now** (wording, no numbers that the rerun changes), one branch `ms-specdiff-wording`:
D8 (EPM bog component covers 9 of 10 countries; name EPM as the source of "mapped bog peatland polygons"), D9 (remove l. 875), D13, M2 (drop "floor"), M5 (subsample without replacement), M6 (ruler weights from five fits; reword after M3), M7 (rfsrc version and defaults), J4 (clamped at both ends), J5 (state why the fence is on the pairwise scale), J7 (FNN, elevatr, … ; versions from sessionInfo after the rerun), M9 (move bog AUC to the per-bin sentence).

**After the rerun** (they quote numbers or describe changed code), one branch `ms-specdiff-results`:
P1 (S1 Table: define the 9 palaeo layers; cite Stroeven et al. 2016, Seguinot et al. 2018), D1/D6/D10 (site polygons delimit protected areas; lineage geometries → cells → rows; recount large sites), D2 (the new draw), D3/P2/P5/P6 (one no-data rule, the five zero-filled variables, fill after resampling), D4 (effective DEM resolution), D7 (same bog-edge buffer in both blocks), D11, D12, P7, P8, M1, M3, M8, J1 (ms only, decided 2026-12-07: l. 613 says scores at training cells are in-bag; l. 786 no longer read as fit; no OOB substitution in code), J2, J3, P3 ("model-free, design-corrected"; Table 2, Fig 2 B, Discussion (i) re-read against the weighted numbers).

## Order

1. Now, in parallel: finish 1; branches 2, 4, 6, 7, 8, 9, 10, 11; `ms-specdiff-wording`.
2. Then 3 (after 2), then 5 (after 3).
3. Rerun; audit digest; notebook entry.
4. `ms-specdiff-results`; re-read Discussion (i) against P3 (a) before anything else in the Discussion.
