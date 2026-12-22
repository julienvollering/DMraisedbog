# Code check: training data, predictors and the model-free description

Decisions made by Claude on JV's instruction (2026-12-22: document, no step-by-step
approval). To undo one, revert its commit or restore the lines from git.
Text checked: Methods "Training data: three classes in two blocks", "Predictors", "A
model-free description of climate occupancy"; Results "Training data", "Where the future
takes today's raised bogs"; S1 Text, S1 Table, S4 Table. Code checked: all `R/pl0_*.R`,
`R/pl2_createModelingFrame.R`, `R/pl2_exploreOccupancy.R`, `draw_stratified_absences()`,
`ms/make_figures.R`, `ms/_setup.R`.

## Decisions

| # | Where | What | Done | Reason |
|---|---|---|---|---|
| T1 | all `pl0_` scripts, createModelingFrame, config, functions | Headers cited plan sections; several comments described earlier versions | headers now say where each output is reported; comments corrected; parsed code unchanged | rule 2 |
| T2 | ms.qmd, S1 Table labels | "over all centuries since deglaciation" | text corrected: one centennial slice every 500 years (33 slices from 16 ka) | that is what `pl0_prepareCHELSATrace.R` reads |
| T3 | supplement, S1 Text | The raised-bog mask buffers "peatland-map polygons" | text corrected: the vegetation plots are buffered by 250 m too | `pl0_buildEPMmask.R` |
| T4 | ms.qmd, design decision 5 | Skill read on the bio10 *offset* | text corrected: on bio10 itself | skill revision, 2026-12-22 |
| T5 | exploreOccupancy | Quantile table, two boxplots, grid figure, warm-evidence map | deleted | not reported; `fig-occupancy` is built in `make_figures.R` |
| T6 | exploreOccupancy | bio12 version of the grid | kept, tagged | the check behind using growing-season precipitation |
| T7 | exploreOccupancy | Header: precipitation "nearly constant" between scenarios | corrected | gsp rises by about 1 SD |
| T8 | make_figures | Eight numbers the text never uses | deleted | not reported |

The typed counts in S1 Text were recomputed and are right: 1,316,777 non-peat, 61,181 other
peatland, 175,356 mixed and 197,158 unlabelled cells; 1,137 presences, 1,116 after the screen.
"Mostly water in Norway and human land cover in Europe" also holds: water is the reason for 64%
of the absence candidates dropped in Norway (89,181 of 140,029), cropland or built-up land for
68% in Europe (959,477 of 1,405,253).

## Open points for JV

1. **Domain.** The text gives the European domain as mire region IV within the EU-27. The code
   also limits it to where the European peatland map has data and to the extent of the 5 km
   climate grid.
2. **The typed counts in S1 Text have no guard.** They will not follow a rerun of
   `pl0_labelNorwayBlock.R`.
