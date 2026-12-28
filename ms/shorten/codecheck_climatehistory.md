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

## Decided by JV (2026-12-28)

1. **Reference hull** (today's Norwegian and European raised-bog cells): S2 Text defined it but
   no share was reported. Sentence dropped, with the code that computed it and
   `climatehistory_reference.csv`. For the record, the share of pixels inside it was 98% under
   SSP1-2.6 (33% for the Norwegian cells alone) and 7% under SSP3-7.0 (0.2%).
2. **The SSP1-2.6 precedent is thin**: Results now say so, next to the hull shares. At t0 = 6 ka
   7% (TraCE21k) and 11% (EPOCH-2) of pixels are outside the hull, but 71% and 43% are outside
   the 95% density region and 92% and 97% are warmer than their own past. Guarded in `_setup.R`.
   Of the pixels inside the hull but outside the density region, 99% and 81% have a real past
   climate of some bog pixel within 0.25 °C and 10% precipitation: rare, not an artefact of the hull
   (one-off check, not in the pipeline).

## Open point for JV

1. **A caveat is not in the text**: 168 of the 614 pixels lie below 150 m, where the ground
   may have emerged from the sea after deglaciation, so their past may start too early.
