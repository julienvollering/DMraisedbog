# Ledger: Results, "Training data" (R7)

Status (2026-12-14): **open.** Under budget (97 words, budget 120), so no full decision
table (plan, section 3 table): known fixes, then the outside reader. The section sets up
**C1** (the warm edge of the raised-bog class in the pooled data, 18.0 °C, against which
the mapped bogs' future is read) and **C5** (warm non-peat cells beyond anything Norwegian,
so the model has seen warm climates, just not warm raised bogs).

## Known fixes, applied without a decision table (97 -> 100)

- Two sentences on one line (manuscript convention): split, one sentence per line.
- "The 4 1 °C strata" (two numbers run together): the stratum count dropped; now
  "(1,083 per 1 °C stratum) in the strata wholly warmer than any Norwegian training cell".
- "Beyond the Norwegian envelope" (undefined): replaced by what it meant, "wholly warmer
  than any Norwegian training cell" (the filter in setup: strata starting at or above
  `no_train_bio10_max`).
- "Extend the warm edge ... by 1.6 °C" did not match the printed ends (18.0 - 16.5 = 1.5;
  the difference is taken before rounding): now "from 16.5 to 18.0 °C".
- "Norwegian raised bogs" / "European presences" -> "raised-bog cells" (the ranges are
  over training rows, `bog_tr` in `ms/make_figures.R`, not over polygons or all presence
  cells).
- Fig 1 caption: 766 European presence cells against 748 in the text and Table 1; the
  caption now adds "748 after the land-use screen" (the Methods explain it).

**Open, for JV (not changed):**
1. Fig 1 caption: 564 mapped raised bogs; later Results use 563 (the polygons with a
   screened cell, Methods "Projection"). Proposed: leave (the figure shows all 564).
2. Fig 1 caption: "mire region IV" where the Methods heading says "typical raised bog
   region". Proposed: "the typical raised bog region (region IV)", as the Methods do.

## Cold-read questions (for JV, optional)

1. How much warmer than the Norwegian raised bogs are the warmest raised bogs the model
   saw? (Expected: 1.5 °C, 16.5 -> 18.0 °C.)
2. Has the model seen climates warmer than 18 °C at all? (Expected: yes, European absences up
   to 21 °C, among them 4,332 non-peat cells above the Norwegian maximum, but no raised
   bog.)
