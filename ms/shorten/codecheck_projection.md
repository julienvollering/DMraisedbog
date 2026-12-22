# Code check: the model, projection, milder scenario, restoration, software

Decisions made by Claude on JV's instruction (2026-12-22: document, no step-by-step
approval). To undo one, revert its commit or restore the lines from git.
Text checked: Methods "The model", "Projection", "Which raised bogs persist under the milder
scenario", "Restoration and protection", "Software"; Results from "Projected change at the
mapped raised bogs" on; S6, S8, S9 and S10 Table; S1 Fig. Code checked: `R/pl2_predict.R`,
`R/pl2_interpret.R`, `R/pl2_mapReliability.R`, `R/pl2_compareScenarios.R`,
`R/pl2_persistenceSeparation.R`, `R/pl2_restorationProtection.R`, `R/pl2_calibrationCheck.R`,
`ms/make_figures.R`, `ms/_setup.R`.

## Decisions

| # | Where | What | Done | Reason |
|---|---|---|---|---|
| P1 | calibrationCheck | Prior-shifted ("calibrated") P(bog), its reliability diagram, the loss criterion on it, expected areas | deleted | not in the manuscript, which treats the scores as balanced vote shares |
| P2 | calibrationCheck | Footprint cut sweep, area-matched cut, "reference minimum" criterion, variant on in-sample probabilities | deleted | not reported; the over-call sentence and S8 Table read other rows |
| P3 | calibrationCheck | Production fit's own out-of-bag reference; class the lost cells go to | kept, tagged | the first shows why the larger reference forest is needed; the second backs "lost to non-peat" |
| P4 | compareScenarios | Cell transition table, polygon persistence and change tables, diagnostic map | deleted | nothing read them; `make_figures.R` counts the polygons |
| P5 | mapReliability | Two in-script maps | deleted | `fig-reliability` replaces them |
| P6 | predict, interpret, persistenceSeparation, restorationProtection | Headers and stale comments | rewritten; parsed code unchanged | rule 2 |
| P7 | make_figures | 22 numbers the text never uses (scores, latitude, restoration counts) | deleted | not reported |

The text matches the code on: the forest's settings, the projection domain, the polygon means
and their predicted class, both loss criteria and the reference forest, the block
cross-validation, the 3 km and 250 m rules, the half-area rule for protection, and the tests.
The software table's versions match those installed and logged.

## Open points for JV

1. **Calibrated probabilities are gone from the pipeline** (P1). If a reviewer asks for
   prevalence-corrected probabilities, restore them from git (`git show e896344:R/pl2_calibrationCheck.R`).
2. **Packages used but not in the software table**: patchwork 1.3.2 (figures), mgcv 1.9-4 (the
   additive models of S3 Fig), foreign and httr2 (reading and fetching registers). mgcv does
   statistical work, so it is the one a reader could miss.
3. The comment under the table in `ms.qmd` still names the 2026-12-09 rerun as the source of the
   versions.
