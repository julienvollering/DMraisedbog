# Work plan: spec-diff fixes

Source: the **Triage** table in `review/specdiff_report.md` (JV's decisions, merged 2026-12-07 in 9771b05).
This file turns the decisions into branches, an order of work and one pipeline rerun.
Finding ids (P1, D1, …) refer to that report; its notes on P1, D1, D3/P2 and P3 hold the details and are not repeated here.

## Principles

- **One full rerun, not several.** P1 already forces a rerun from `pl0_prepareCHELSATrace.R`, which sits upstream of `pl0_collatePredictors.R` and therefore of everything. Every other code fix is merged first, then the pipeline runs once.
- **Code before ms, except where the text does not depend on numbers.** Ms edits that quote counts, shares or skill wait for the rerun; pure wording fixes can go in now.
- **Empty decision cells:** ms fix where possible; code only for defects the ms cannot fix (rule from the Triage header). Applied below as M10, M11, J6 → code; the rest → ms.
- **Five branches, one commit per finding.** A branch is a review unit (one theme, one merge); its commits follow the findings, so each can be reviewed and reverted on its own. Work goes sequentially in the scratch worktree; the only other worktrees are the existing `fix-paleo-icefree` one (removed once it merges) and one for the rerun.

## Decision: the absence draw (D2 + P3)

Decided by JV on 2026-12-07: **the same number of absences in every 1 °C bio10 stratum, with no warm floor.**
Each class in each block gets its budget split equally across the strata; a stratum with fewer available cells than its share gives all it has, and the shortfall is redistributed equally over the others (water-filling, as now, minus the floor).
- Simpler: `floor_frac` and the warm-stratum threshold go from the code, and "minimum share" from the ms. The ms says: "the same number of absences in every 1 °C stratum, capped by availability, with the shortfall redistributed".
- Keeps the warm edge: equal allocation already over-samples the warm strata relative to area (most of the P3 effect comes from equal allocation, not from the floor), so warm partitions and warm reliability bins keep their rows. Expected warm share for EU non-peat about 29% instead of 38% (D2 finding).
- P3 stays option (a): the occupancy table is design-weighted (available / drawn per block, class and stratum), which works under any allocation rule.
- Not in this plan: option (b) (design weights in the fit) or (d) (sensitivity refit), to test whether the warm edge is a design artefact. They can follow the rerun if wanted.

## Branches

Status 2026-12-08 (evening): 1-4 merged into `main` (3 in 7e5606e); rerun prepared, not started (see The rerun); 5 not started.

| # | branch | findings | when | worktree | status |
|---|---|---|---|---|---|
| 1 | `fix-paleo-icefree` | P1, P4 | standalone run finished 2026-12-07 | its own (removed) | **merged** 2026-12-08 (fa02742) |
| 2 | `training-blocks` | D1, D10, D3, P2, D2, D5, D7, D4, J6 | done 2026-12-08 | scratch | **merged** 2026-12-08 (8047ffe, 1ac6718) |
| 3 | `pl2-fixes` | M3, M11, M1, J2, P3 (a), M10, M4 | done 2026-12-08 | scratch | **merged** 2026-12-08 (7e5606e; fd91b13..cd53be6) |
| 4 | `ms-specdiff-wording` | D8, D9, D13, M2, M5, M6, M7, M9, J4, J5, J7 | done 2026-12-08 | its own (removed) | **merged** 2026-12-08 (fast-forward, d04b01b..74ea235) |
| 5 | `ms-specdiff-results` | the rest of the ms items (below) | done 2026-12-09 | scratch | **ready for review** (9f66c96..) |

### 1. `fix-paleo-icefree` (pl0, TraCE)

Done in code. Remaining: check the 1 km Alpine ages from the standalone run of `pl0_prepareCHELSATrace.R` against the 2 km test, then merge.

**Status 2026-12-08: check done, merged into `main`** (fa02742). `paleo_years_icefreeland` from the finished run (written 2026-12-07 14:57), read at the current frame rows (nearest cell): EU bog median 16.1 ka and 42% at 22 ka (2 km test: 16.1, 40%); NO bog median 10.8 ka (same). Differences, judged expected but for JV to accept: 17 EU non-peat rows NA (still ice-covered today) instead of 48, as the 1 km present-day ice is smaller; NO bog maximum 15.0 ka (early-deglaciated coast, not inspected); EU non-peat minimum 0.01 ka (Alpine cells the simulation deglaciates only recently). `data/CHELSA/paleo_derived/` already holds this branch's output, so `data/` is ahead of `main` until it merges. After merging, remove the worktree with `tools/Remove-Worktree.ps1`.

**Merged 2026-12-08 (fa02742); branch and worktree removed.** `data/CHELSA/paleo_derived/` and `main` agree again.

### 2. `training-blocks` (pl0): both blocks built the same way

Everything behind the ms claim that the two blocks follow "the same labelling logic". Commits in this order (later ones depend on earlier ones in the same files):

**Status 2026-12-08: all done, merged into `main`** (8047ffe, then 1ac6718; 7 commits, one per item below; D3 and P2 split into two). No pipeline script run; each change tested read-only on current outputs (details in the commit messages and in `notebook.md`, 2026-12-08). Departures from the plan as written:
- **P2 (decided by JV 2026-12-08):** the EU path cannot take "the `project()` no-data rule": GDAL's warp and terra's bilinear extract give different values next to an NA native cell, and no point rule reproduces GDAL (7,679 gdd10 mismatches in a 200 km test window). Instead the sentinel mask and the threshold zero fill run once on the native CHELSA grid, before interpolation, in `prepare_native_climate()` for both paths. The assertion `assert_native_matches_stack()` (in `pl2_createModelingFrame.R`) passes in all 41 native layers over 56,916 Norwegian rows on a freshly projected stack. The native fill changes each threshold variable in ~14-16% of Norwegian training rows.
- **D1:** `pl0_rasterizePresenceAbsence.R` has no EU part; the EU cells are built in `pl0_collateEuropeanRaisedBog.R`, and `Presences_EU` now holds one point per cell (766: 675 small-site centre cells + 91 Q11 cells).
- **D4:** the parts cache is keyed to the recipe (`output/pl0/eu_terrain_parts_z10_mean250m/`); the old `output/pl0/eu_terrain_parts/` is unused, not overwritten.
- **J6:** its own script, `R/pl0_buildAR50landMask.R` (in RUNALL before `pl0_collatePredictors.R`); reproduces the existing mask cell for cell (5,294,409 land cells).
- **Side finding:** the stored Norway stack (2026-10-07) differs from point bilinear in bio10 at 3,788 rows at 63.7-66.2 N (up to 0.33 °C); a fresh `project()` does not. Cause unknown; the rerun replaces the stack and the assertion guards it.

1. **D1, D10** – EU presences: 1 km² rule on whole sites (sum of part areas per `SITECODE`); small sites rasterised by the centre rule as in Norway; Q11 points in large sites one cell each. `pl0_collateEuropeanRaisedBog.R`, `pl0_rasterizePresenceAbsence.R` (EU part). Start from `review/specdiff/checks/d1_presence_options.R`; expected 766 cells.
2. **D3, P2** – one native-extraction path: EU absence pool stratified on bio10 from `extract_native_predictors()`; EU path takes the `project()` no-data rule; path-equivalence assertion (Norwegian training coordinates through `extract_native_predictors()` agree with the regional stack) added to the phase-2 assertions; 5 km stack demoted to a working grid (summaries in `pl0_collateEuropeanRaisedBog.R` take native bio10; rename file and header). `R/functions.R`, `pl0_sampleEUabsences.R`, `pl0_collateEuropeanRaisedBog.R`, `pl0_buildEUdomain.R`.
3. **D2, D5** – equal allocation per stratum without the warm floor (see Decision); `idx[sample.int(length(idx), n)]`. `R/functions.R` (`allocate_across_strata`, `draw_stratified_absences`), `config.R`/registry (remove `floor_frac` and the warm threshold).
4. **D7** – drop the ring of cells adjacent to bog cells from the Norwegian absence pool, as in the EU block. `pl0_labelNorwayBlock.R`.
5. **D4** – EU DEM at zoom 10, aggregated to exactly 250 m before slope; log the DEM resolution per chunk. `pl0_buildEUterrain.R`. Invalidates `output/pl0/eu_terrain_parts` (slow to rebuild; happens in the rerun).
6. **J6** – restore the AR50 land mask construction (`output/ar50_250m_land_EPSG3035.tif`) as a step in `pl0_collatePredictors.R` or its own pl0 script. Acceptance test: reproduces the existing file cell for cell before it is allowed to overwrite it.

### 3. `pl2-fixes`: model, evaluation, projection, figures

**Status 2026-12-08: all done, merged into `main`** (7e5606e; 7 commits, one per finding, in the order M3, M11, M1, P3, M4, J2, M10). No pipeline script run; each change tested read-only on current outputs (details in the commit messages and `notebook.md`, 2026-12-08). Choices and departures:
- **M3:** bog-class VI, not `perf.type = "gmean"` (rfsrc's G-mean is the two-class `imbalanced()` metric). The cross-checks (randomForest, glmnet) report their bog-class value too.
- **M1:** also in `pl2_evaluate.R`: the pairwise arm now fits one forest per training partition (5 fits, not 20 seed refits). New `n_models` column; the CI guard is on it.
- **J2:** the mask is applied where the scenario stacks are written (`pl2_createModelingFrame.R`, new `landuse_screen_raster()`), not only in `pl2_predict.R`, so every reader of the stacks shares the domain. 26% of the cells predicted bog today (current outputs) are outside it.
- **P3:** weights use the stratum the draw recorded (joined by coordinates), not one re-derived from frame bio10. `make_figures.R` Fig 2 (B) and `tbl_occupancy` adapted provisionally (per block, weighted); **`ms.qmd` `oc()` and the Table 2 text break until branch 5.**
- ms items this branch creates for branch 5: M1 (`n_models`; "5 training partitions x 4 test partitions"), M3 (`static_share` and the 55.5% figure now read the bog-class ruler), J2 (projection mask definition; S6/S8 areas), P3 (Table 2, Fig 2 B, l. 683-684, Discussion (i)).

1. **M3, M11** – DI ruler on bog-class VI (or `perf.type = "gmean"`); weight-mass diagnostic filtered to rfsrc. `pl2_weightFeaturesDataPartitioning.R`, `pl2_freezeDIRuler.R`.
2. **M1** – cluster bootstrap over the 5 training partitions, not 20 folds. `pl2_evaluate.R`, `pl2_fitErrorProfiles.R`.
3. **J2** – apply `landuse_screen_keep` to the projection. `pl2_predict.R`, and whatever reads the projection extent (`pl2_calibrationCheck.R`).
4. **P3 (a)** – design-weighted prevalence per block, no pooled cross-block contrast. `pl2_exploreOccupancy.R`; port `review/specdiff/checks/p3_design_weighted_prevalence.R`.
5. **M10** – stale comments (list in the M10 finding).
6. **M4** – `ms/make_figures.R` takes the partition axis from the registry `axis_rule`.

### The rerun

After 1-3 are merged (all are, 2026-12-08): one full run of `R/RUNALL.R` from `pl0_prepareCHELSATrace.R`, in its own worktree (it ties up a session for hours).
Before starting: no other `Rscript` running; all of `data/` and `output/` kept on the device (on 2026-12-07, 87.5 GB of `data/` and 2.2 GB of `output/` were still online-only); cached parts invalidated by D4 and J6 deleted deliberately, others kept (D4: delete `output/pl0/eu_terrain_parts/`, the z9 parts, now unused; J6 invalidates no cache).
**Prepared 2026-12-08 (not started).** Worktree `.claude/worktrees/specdiff-rerun`, branch `specdiff-rerun` from `main` 7e5606e, `data/` and `output/` junctioned to the main checkout; `to_run` in `R/RUNALL.R` starts at `pl0_prepareCHELSATrace.R` (the three survey/download scripts above it are untouched by the fixes, so the end-of-run "files nothing wrote" report is skipped). Checked: no pipeline `Rscript` running (the four running are `btw::btw_mcp_server()`); `data/` (1,080 files, 123.1 GB) and `output/` (240 files, 10.9 GB) all pinned to the device, none online-only; C: 27.9 GB free (pl0_collatePredictors.R alone has reached 15 GB of terra scratch); z9 cache `output/pl0/eu_terrain_parts/` already gone, z10 cache not yet built, so `pl0_buildEUterrain.R` fetches every elevatr part (slow, network); `pl0_prepareCHELSATrace.R` reuses `data/CHELSA/paleo_derived/` (rule tag v4 matches); `data/Seguinot2018/` and `data/Stroeven2016/` present; hdf5r, randomForestSRC, FNN, elevatr, terra, sf, MIAmaxent, quarto 1.11.9 available.
Start, from the worktree root: `Rscript --vanilla R/RUNALL.R`.
After: read `output/audit_digest.html` (expect the P1 and stale-input checks to pass), record the rerun in `notebook.md`, and diff the headline numbers (`diff_summary()`).

### 4. `ms-specdiff-wording` (`ms/ms.qmd`, S1/S2 Text): can start now

Wording only, no numbers that the rerun changes:
D8 (EPM bog component covers 9 of 10 countries; name EPM as the source of "mapped bog peatland polygons"), D9 (remove l. 875), D13, M2 (drop "floor"), M5 (subsample without replacement), M6 (ruler weights from five fits; reword after M3), M7 (rfsrc version and defaults), M9 (move bog AUC to the per-bin sentence), J4 (clamped at both ends), J5 (state why the fence is on the pairwise scale), J7 (FNN, elevatr, … ; versions from sessionInfo after the rerun).

**Status 2026-12-08: done, merged into `main`** (fast-forward to 533441f; 11 commits, one per finding, `ms/ms.qmd` only; not rendered; branch and worktree removed). Built in its own worktree `.claude/worktrees/ms-specdiff-wording`, since scratch held uncommitted `pl2-fixes` work. Choices beyond the triage text: D9 also drops "but not climatic coverage" from the Methods sentence that cited the removed S1 sentence; M6 leaves an HTML note to name the importance column once M3 merges; M7 gives the defaults resolved on randomForestSRC 3.6.2 (mtry 7, nodesize 1, gini, nsplit 10) in S1 Text; J7 adds `[TODO cite: ...]` for packages without a bib entry and leaves versions for the rerun's sessionInfo.

### 5. `ms-specdiff-results`: after the rerun

They quote numbers or describe changed code:
P1 (S1 Table: define the 9 palaeo layers; cite Stroeven et al. 2016, Seguinot et al. 2018), D1/D6/D10 (site polygons delimit protected areas; lineage geometries → cells → rows; recount large sites), D2 (the new draw), D3/P2/P5/P6 (one no-data rule, the five zero-filled variables, fill on the native grid before interpolation; `ms.qmd` l. 468 and `make_figures.R` `n_eu_presence_geometries` still use the old `eu_mask_summary.csv` quantity names, now "presence cells ..."), D4 (effective DEM resolution), D7 (same bog-edge buffer in both blocks), D11, D12, P7, P8, M1, M3, M8, J1 (ms only, decided 2026-12-07: l. 613 says scores at training cells are in-bag; l. 786 no longer read as fit; no OOB substitution in code), J2, J3, P3 ("model-free, design-corrected"; Table 2, Fig 2 B, Discussion (i) re-read against the weighted numbers).
Start by re-reading Discussion (i) against P3 (a), before anything else in the Discussion.

**Status 2026-12-09: done on `ms-specdiff-results`, not merged** (scratch; 20 commits from 9f66c96, one per finding or group; `ms/ms.qmd`, `ms/make_figures.R`, `ms/tables`, `ms/figures`). `make_figures.R` rerun on the rerun's outputs; every inline expression and guard evaluated, and `quarto render ms/ms.qmd` succeeds. For JV to read:
- **The rerun changed results the text asserted** (f191b10): under SSP3-7.0, 3 of 543 polygons and 153 cells (0.12%) keep the raised-bog class (was none; the strict criterion still keeps none); persistence separation weaker (gdd10 alone 0.89 at 200 km); warm-bin bog AUC no longer the lowest; 47 cells beyond the AOA threshold. Abstract skeleton (hand-typed) updated: 8% not 13% by class under SSP1-2.6.
- **P3 / Discussion (i):** the European wet column drops 33-fold above 18 °C when weighted, but on one raised-bog cell, and the presence rule left out large sites reaching 19.5 °C. Discussion (i) now calls the occupancy line the weakest of the three; (vii) notes that the fit is not design-weighted.
- Over-calling in the footprint is now 105-fold (117,562 cells predicted bog against 1,116 mapped), inline, not commented on.
- Typed by hand: Norwegian screen loss (21 of 1,137) and the S1 label counts (from the knitted `pl0_labelNorwayBlock.html`, not written to a CSV); elevatr, rnaturalearth and foreign versions (installed, not from sessionInfo). Seguinot et al. 2018 has no bib entry (`[TODO cite]`).
- `make_figures.R`: `n_eu_presence_geometries` renamed `n_eu_presence_cells`; new `future_bog_share_above_no_bog_max`; Fig 5 (B) gains a "SSP3-7.0 only" class; S1 Table palaeo definitions and sources.

## Order

1. Finish 1 (check, merge). Meanwhile 2 in scratch; 4 can be slotted in whenever scratch is between code branches. *(2026-12-08: 1, 2 and 4 merged.)*
2. 3, after 2 is merged. *(2026-12-08: merged, 7e5606e.)*
3. Rerun; audit digest; notebook entry. *(2026-12-08: prepared on `specdiff-rerun`, not started.)*
4. 5.
