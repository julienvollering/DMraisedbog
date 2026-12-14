# Ledger: Results, "Projected change at the mapped raised bogs" (R6)

Status (2026-12-14): **known fixes applied; outside reader next.** Under budget (253 words
on the corrected count, budget 280), so no full decision table (plan, section 3 table):
known fixes, then the outside reader. The section exists for **C1** (nearly all mapped
raised bogs leave the raised-bog class under SSP3-7.0) and **C2** (they move to non-peat,
not to another peatland), with the **C8** caveat (the map is raised-bog-like climate,
about 100 times the mapped area in the footprint).

## Known fixes, applied without a decision table (253 -> 280)

- Terms not on the list: "in-bag" and "out-of-bag" replaced by plain words (the polygons
  are training data; the footprint test scores each cell only by trees that did not see
  it); "argmax" out of the Table 2 caption.
- "Majority class" was wrong for three classes (the map is `which.max`, a plurality, not a
  majority; `ms/make_figures.R`, class share): now "predicted (most probable) class" in
  the prose and the Fig 5 caption.
- "Raised-bog score" first appears in Results here: defined in one clause, pointing to
  Methods ("The model").
- "Leave the peat-supporting climate altogether" overstated C2 and restated the reason for
  three classes (Methods' job): now "not ... another kind of peatland but ... climates
  where the model predicts no peatland at all".
- "Mainland Norway as a whole" -> "all of mainland Norway that passes the land-use screen"
  (the shares are of the screened domain, as Methods says).
- "Polygons" -> "mapped raised-bog polygons" at first use (the unified denominator, 563).

**Open, for JV (not changed):**
1. The Fig 5 legend (in the image) still reads "majority class" and "P(raised bog)";
   fixing it needs a rerun of the figure in `ms/make_figures.R` (`class_map()`,
   `prob_map()`). Proposed: "predicted class" and "raised-bog score".

## Cold-read questions (for JV, optional)

1. Why is the share of polygons predicted raised bog today (96%) not evidence that the
   model is right? (Expected: they are training data; the test is the footprint check.)
2. What do the lost raised bogs become, and why does it matter? (Expected: non-peat, not
   other peatland: they leave peatland climate, C2.)
3. What does the Norway-wide map show, if not raised bog? (Expected: raised-bog-like
   climate, about 100 times the mapped area in the footprint.)
