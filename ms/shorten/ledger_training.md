# Ledger: Results, "Training data" (R7)

Status (2026-12-14): **closed (97 -> 107).** Under budget (97 words, budget 120), so no full decision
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

> I dont see anything wrong with removing the Land-use screened bog for consistency.

2. Fig 1 caption: "mire region IV" where the Methods heading says "typical raised bog
   region". Proposed: "the typical raised bog region (region IV)", as the Methods do.

> Good.

## Cold-read questions (for JV, optional)

1. How much warmer than the Norwegian raised bogs are the warmest raised bogs the model
   saw? (Expected: 1.5 °C, 16.5 -> 18.0 °C.)
2. Has the model seen climates warmer than 18 °C at all? (Expected: yes, European absences up
   to 21 °C, among them 4,332 non-peat cells above the Norwegian maximum, but no raised
   bog.)

## Outside reader, first pass (2026-12-14)

Summaries right; it read the section as setting up the model-free grid, the offset curves
and the projection. Fixed:
- "25 absences per bog cell in each of the two other classes": absent of what, when one
  class is other peatland? -> "25 cells of each of the two other classes per raised-bog
  cell". (Table 1 caption and Methods keep "absences", the draw's name.)
- "The strata wholly warmer than any Norwegian training cell": which strata, which lower
  end? -> "Above 18 °C, warmer than any Norwegian training cell" (inline, from the strata
  read in setup).
- "European absences reach 21 °C": both classes? -> "European cells of the two other
  classes".
- Only non-peat was reported in the warm strata; the three-class argument needs other
  peatland too. Added: only 586 other-peatland cells above 18 °C, all the candidates
  there (setup `op_warm`; guards: every warm other-peatland stratum drawn out, and it
  starts at the same 18 °C as the non-peat strata). This also answers R6 open point 3
  (does the pooled data hold warm other-peatland cells?): a few, all there are.

Not changed:
- "Median 15.5 °C" against 15.55 °C in Methods ("Projection"): different quantities
  (Norwegian bog cells; pooled training bogs), both right.
- The link to the bogs' future bio10 against 18.0 °C: the next subsection opens with it.
- The 25x rule stated in Methods, prose and caption: left (the prose number is the
  section's denominator).
- **For M9 (Methods, Partitions):** "five equal groups of 373" cannot hold for 1,864
  cells (5 x 373 = 1,865); the partitions are 373 or 372. Fix there.

Counts: 100 -> 113 (budget 120; Results 1,724 against 2,400). Rendered: no unresolved
references.

**Open, for JV (not changed), adding to the list above:**
3. Fig 1: green points on the green domain in A; the footprint is orange in A and a
   black outline in B; Europe gets a before/after-screen count, Norway does not (1,137 ->
   1,116; S1 Text). Proposed: leave the colours; add the Norwegian count only if you want
   the caption symmetric.

> Yes, add the Norwegian count, but keep the colours. The caption should be clear about what is being shown.

## Outside reader, second pass (2026-12-14)

Summaries right. Fixed:
- "Against 25 cells ..." read as needing work to see a 25:1 ratio -> "with 25 cells".
- "Above 18 °C, warmer than any Norwegian training cell": why 18 when the Norwegian
  maximum is 17.1? -> the clause dropped; "Above 18 °C they include ..." now follows the
  18.0 °C warm edge of the raised-bog class directly.
- "Reach 21 °C" against four 1 °C strata above 18 (18-22): now one decimal (21.1 °C).

Not changed (some open, for JV below):
- Table 1 caption "Absences" for other peatland: the draw's name in Methods; left.
- "(current climate)" in the Table 1 caption: it dates the bio10 values, not the counts;
  left.
- "All the candidates there" needs the Methods' shortfall rule; left (Methods give it).
- Fig 1 caption: polygons (564) against cells (1,116), green on green, and the domain
  read as a list rather than an intersection -> open point 4.

Counts: 113 -> 107 (budget 120; Results 1,718 against 2,400). Rendered: no unresolved
references.

**Open, for JV (not changed):**
4. Fig 1 caption: "region IV within the EU-27, the countries mapped ..., and the
   climate-data extent" reads as a list; the Methods intersect them. Proposed: "the
   intersection of ...", with open point 2's wording.

> Good.

5. Both readers wanted the bogs' projected bio10 against the 18.0 °C edge here; the next
   subsection opens with it (median 15.5 -> future, share beyond 18.0 °C). Proposed:
   leave (no repetition across subsections).

> Follow proposal.

6. Bad color contrast of points in panel B against the inferno colormap. 

> JV: remove the points from panel B?

## JV's answers applied (2026-12-14)

- 1: Fig 1 now shows the 563 polygons the Results count. The one polygon with no cell
  left after the land-use screen is dropped (`ms/make_figures.R`, Fig 1 block, IDs from
  `scenario_comparison_polygons.csv`), and the caption counts `n_polygons_scenario`.
  The Methods sentence on the 564 dissolved polygons still points to the figure; the
  Methods ("Projection") say why one is missing.
- 2 and 4: caption reads "the intersection of the typical raised bog region (region IV)
  with the EU-27, the countries mapped by the European Peatland Map and the climate-data
  extent".
- 3: Norwegian count added ("1,116 raised-bog cells", inline). Colours kept.
- 5: left, as proposed.
- 6: points removed from panel B. B now shows the footprint over bio10 only; caption
  changed to match.

Only the Fig 1 block was rerun (it rewrote `fig_studyarea.png`; no table). Text counts
unchanged (107; captions not counted). Rendered: no unresolved references.

## Fig 1 layout (JV, 2026-12-14)

A larger relative to B, B's legend inside the plot area, to show the surveyed presences
in eastern Norway in more detail; inset map only if needed. Done in `ms/make_figures.R`:
A cropped to the domain and the survey footprint (Finnmark and the far north out, pad
150 -> 60 km), widths 1.1:1 -> 1.9:1, legend top-left inside B. At 7.5 x 4.6 in, A is
bound by the height: it is about 25% larger than before, and more width only adds white
space. Variant at 7.5 x 6 in (scratchpad, not committed) fills A's width; offered to JV.

JV chose the 7.5 x 6 in version (Norway about the same size in A and B); committed.

## Closing (2026-12-14)

No direct edits from JV; closed after the Fig 1 changes. Cold-read questions not
answered. Rendered to HTML: no unresolved references.

Closed at 107 words. Results total 1,718 against 2,400.
