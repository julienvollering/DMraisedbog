# Code check: "The climate history of today's raised bogs"

Decisions made by Claude on JV's instruction (2026-12-22: document, no step-by-step
approval). To undo one, revert its commit or restore the lines from git.
Text checked: Methods section, Results "The future against the bogs' own past", Fig 3,
S2 Text, S7 Table. Code checked: `R/pl2_exploreClimateHistory.R`,
`R/pl0_prepareCHELSATraceSeries.R`, `R/pl0_prepareEPOCH2.R`,
`R/pl0_prepareBaselineOffsets.R`, `ms/make_figures.R`, `ms/_setup.R`.

## Decisions

| # | Where | What | Done | Reason |
|---|---|---|---|---|
| H1 | exploreClimateHistory | t* and the 0.95 coverage threshold | deleted | not in the manuscript |
| H2 | exploreClimateHistory | GCM-cell bootstrap (`lo`, `hi` in `climatehistory_coverage.csv`) | deleted | S2 Text, Limits: the shares are "not estimates with a sampling error"; no reader used the columns |
| H3 | exploreClimateHistory | Definition 1b, "not drier" | deleted | not reported |
| H4 | exploreClimateHistory | Figures: coverage, trajectories, slices, exceedance map | deleted | superseded by `fig_climatehistory`, or dropped from the manuscript |
| H5 | exploreClimateHistory | Raw record: exceedance, winter and bio18 runs; bio06 row of the HTM anomaly; density version of the reference | deleted | S7 Table reports only the raw hull on bio10 x bio12 |
| H6 | exploreClimateHistory | TraCE baseline against CHELSA (`climatehistory_offset.csv`) | printed only, tagged | diagnostic; its one number was unused |
| H7 | exploreClimateHistory | Low-elevation flag; reference hull | kept, tagged | see open points |
| H8 | exploreClimateHistory | Header and stale comments ("delta version only") | rewritten | points to the manuscript, not to plan sections |
| H9 | make_figures | Ten numbers the text never uses, plus the band-midpoint shares | deleted | not reported |
| H10 | _setup.R | Results: "Neither scenario's conclusion changes with raw TraCE21k values ... or bio18" | guard added | the claim had no check |

The text matches the code on: pixel unit, both records and their baselines, offsets,
ratio and additive precipitation, the 1 mm floor, the deglaciation cap, the pooled hull,
and the t0 sweep.

## Open points for JV

1. **S2 Text defines a comparison it never reports**: the hull of today's raised-bog cells
   ("Its reference counterpart ..."). Computed: 7% of pixels inside it under SSP3-7.0, 98%
   under SSP1-2.6. Quote the shares or drop the sentence.
2. **The density sensitivity does change the SSP1-2.6 picture**, and Results do not say so.
   They name only the two sensitivities that agree. At t0 = 6 ka the unprecedented share is
   7% and 11% by the hull, but 71% and 43% by the 95% density region (S7 Table). S2 Text
   does say that this measure leans towards "unprecedented".
3. **A caveat is not in the text**: 168 of the 614 pixels lie below 150 m, where the ground
   may have emerged from the sea after deglaciation, so their past may start too early.
