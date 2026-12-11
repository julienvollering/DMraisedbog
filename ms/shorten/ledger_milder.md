# Decision table: Results, "A milder scenario"

Status (2026-12-11): **decided by JV, applied, outside reader done twice, JV cold read done,
open points resolved; JV's direct edits next.** 536 -> 323 words, budget 250 (guide only; the Results total of 2,400 holds, now 2,326). Was the furthest over budget of the
Results sections. Values quoted below are from the current render (`ms/ms.html`) and only
help with the decisions; the text lives in `ms/ms.qmd`.

Placement: **B** body, **S** Supplement (table named), **C** code only, **X** cut (said
elsewhere), **M** move to another body section (named). Claims are those in `claims.md`; the
section exists for **C7** (under SSP1-2.6, persistence is a range set by the loss criterion,
and the bogs that keep the class are the coolest).

**JV:** write `ok` or your own placement (and a note) in the JV column.

This table also decides the structural option in plan section 4 ("Milder scenario: numbers to
S6 Table, two sentences of findings in the body"), in a milder form: the findings take about
four short paragraphs' worth of sentences, not two, because C7 has three parts (how much
milder, how much persists by each criterion, which bogs persist).

## Paragraph 1: how much milder the climate is

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| M1 | Median bio10 at cells predicted raised bog today rises 1.2 °C (SSP1-2.6) against 3.5 °C (SSP3-7.0) | C7 | S (S6 Table, which already has these bio10 rows) | M2 says the same thing on the axis the reader already knows from @fig-skill | bio10 | ok |
| M2 | Mapped bogs sit at median offset +0.8 °C (SSP3-7.0: +3.1); 0% lie beyond the warmest training bog (against 86%) | C6, C7 | B, and lead the section with it | The one fact that makes this scenario different in kind, not just in degree: under SSP1-2.6 the mapped bogs stay *inside* the raised-bog training range, so the loss there is not an extrapolation. The current text states the number but not what follows from it | offset from the training bogs | ok |
| M3 | Applicability mask: no cell exceeds the threshold under SSP1-2.6, against 47 under SSP3-7.0 | C6 | M (Reliability section, one clause next to the SSP3-7.0 count) | Reliability is where the mask is read; here it repeats the SSP3-7.0 number | applicability threshold | ok |

## Paragraph 2: how many polygons keep the class, and which

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| P1 | "The loss is smaller but remains the rule"; 108 of 543 polygons (20%) keep the class under SSP1-2.6, 3 under SSP3-7.0 | C7 | B | The headline number of C7 | | ok |
| P2 | "These are the sites whose climate stays within the raised-bog class if warming stays near SSP1-2.6" | - | X | Restates P1 | | ok |
| P3 | Kept polygons are cooler today (median bio10 14.7 against 15.3 °C) and further north (60.3 against 59.9 °N), but interleaved on the map (@fig-scenarios B) | C7 | B (cooler; interleaved); X (latitude) | "Coolest" is the claim; "interleaved" is why the next test is needed. A 0.4° latitude difference adds nothing once they are said to be interleaved | bio10 | ok |
| P4 | gdd10 alone ranks them with AUC 0.94; a gdd10-only forest keeps 0.89 with 200 km blocks held out; terrain and palaeoclimate fall from 0.90 (20 km) to 0.77 | C7 | B (one sentence: present-day summer warmth separates them even across 200 km blocks, terrain and palaeoclimate do not once places are held out; gdd10 numbers); S (S9 Table: the static numbers, block sizes) | The finding is the contrast; why held-out blocks matter is Methods ("Which raised bogs persist"), not repeated here | gdd10, AUC, cross-validated, blocks | ok |
| P5 | "The raised bogs that persist are those at the cool end of today's raised-bog climate" | C7 | B, merged into P3 (said once) | Currently the conclusion comes two sentences after its evidence and repeats P3 | | ok |
| P6 | Raised-bog score still falls at 98% of polygons (mean change -0.60, against -0.79 under SSP3-7.0); "less far but not out of decline" | C7 | B (98% and the phrase); S (mean changes, S6 Table note) | That nearly every polygon still declines is the reason the strict criterion keeps nothing; the means are detail | raised-bog score | ok |
| P7 | "Cell-level areas and the climate shift under each scenario are in S6 Table" | - | B (folded into M2 or P1 as a parenthesis) | Pointer, not a sentence | | ok |
| P8 | Climate history "places SSP1-2.6 at the same edge from the other side": the model removes most polygons, but bogs at least 5-6 ka old have lived through most of it | C4 | X (Discussion viii carries the juxtaposition; "The future against the bogs' own past" carries the numbers) | Interpretation that joins two lines of evidence: Discussion material. Results do not argue | | ok |

## Paragraph 3: the two loss criteria

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| K1 | "How much persists under SSP1-2.6 depends on the criterion for loss, and the predicted class is the lenient one" | C7 | B, as the opening sentence of the section (with K6) | This is C7 itself; the claims context note suggests leading with it. *Why* the class is lenient stays in Methods only | | ok |
| K2 | Of cells predicted raised bog today, 8.3% (683 km²) keep the class under SSP1-2.6; none of 132,390 keeps a score at or above the strict cut (0.58) | C7 | B ("none keeps a score as high as most mapped bogs have today"); S (S8 Table: 8.3%, km², cell count; the cut value is in Methods) | See **population** below: the body states the class result in polygons (P1) and the score result in cells, once each | raised-bog score, strict cut | ok |
| K3 | Mapped raised-bog cells in the survey footprint: 14.7% keep the class, none keep the score | C7 | S (S8 Table has both populations) | A third population for the same finding; the footprint population matters for the calibration check, not here | | ok |
| K4 | Strict result does not hinge on the cut: no cell exceeds 0.55; share kept nears the class value only at cut 0.40 (5.3%; at 0.50, 0.05%) | C7 | B (one clause: "and none would at any cut above 0.55 (S8 Table)"); S (the sweep values) | A reviewer will ask whether the cut decides the result; the answer fits in a clause, the sweep is already in S8 Table | | S only -- too detailed, cant keep all sensitivity numbers in the body |
| K5 | Under SSP3-7.0 the class keeps 0.12% of cells (153) and 0.90% of mapped ones, strict keeps none, highest score 0.37 | C1, C7 | B (one clause: practically none by class, none by score); S (the shares and the maximum, S8 Table) | The contrast between scenarios is C7; the SSP3-7.0 numbers themselves belong to "Projected change" and S8 Table | | ok |
| K6 | Summary: persistence under SSP1-2.6 "is therefore a range, from 8.3% by class to practically none by score"; under SSP3-7.0 practically none and none | C7 | B, merged with K1 at the top (not repeated at the end) | Stated once, first; the paragraph then gives the numbers | | ok |

**Population (for JV).** The current text mixes three populations for one finding: polygons
(20% keep the class), cells predicted raised bog today (8.3%), and mapped cells in the
footprint (14.7%). The strict criterion was only computed for the two cell populations.
Proposed: class in **polygons** (matches @tbl-transitions, @fig-scenarios and C7's "about a
fifth of the polygons"), strict criterion in **cells predicted raised bog today** ("none of
them"), both other cell-level shares to S8 Table. Alternative: report both criteria in cells
(8.3% against none) and keep polygons only in P1; consistent, but the 20% in C7 and in
Discussion (v) would then need a second number next to it.

> JV: Yes, polygons are the ecological unit and should be preferred.

**Order (proposed).** K1+K6 (the range) -> M2 (why SSP1-2.6 is different: inside the training
range) -> P1, K2, K4, K5 (the numbers for each criterion and scenario) -> P6 (scores still fall)
-> P3+P5, P4 (which bogs persist). Expected length about 260-290 words.

> JV: Okay.

**Terms not on the allowed list:** *AUC* (propose adding: the reader has read SDM papers);
*gdd10* (defined in Methods "Which raised bogs persist"; propose writing it out once here as
"growing degree days above 10 °C" or using "present-day summer warmth" with gdd10 in
parentheses); *raised-bog score* and *strict cut* (check they are defined in plain words in
"Projection and reliability mapping" when that section's table is made).

> JV: AUC is allowed, I prefer "growing degree days above 10 °C" (and the general principle of keeping seplled out names close to their abbreviations)

## Cold-read questions for JV (step 4)

1. Under SSP1-2.6, are the mapped raised bogs outside the climate of the raised bogs the model
   was trained on?

> No

2. Why does the section give two answers to "how much persists under SSP1-2.6", and which one
   is the optimistic one?

> Two different possible loss criteria, either argmax class or a calibrated score threshold. The optimistic one is the class criterion, which keeps 20% of polygons. 

3. Which raised bogs keep the class under SSP1-2.6, and why is that more than a statement about
   where they are on the map?

> The cooler ones, and fine scale differences in climate (within region rather than between region) determine where we find these.

## Where the text is

Only in `ms/ms.qmd`. Rewrite: `git diff 4638e78 5c48b04 -- ms/ms.qmd`; reader fixes after it.

**Departures from the table when applying it:**
- K4 (JV: S only): the highest scores (0.55, 0.37) had no home in S8 Table; added as one
  caption sentence there. P6's mean changes likewise went into the S6 caption.
- M2 ("not an extrapolation") got a new guard in the setup chunk (share of mapped bogs beyond
  the warmest training bog under SSP1-2.6 < 5%).

## Outside reader (2026-12-11)

**First pass:** answered a-c correctly. Fixed (326 -> 347): denominator of the 20% named;
the strict cut said as "a score that nine in ten mapped raised bogs reach today"; "differs in
kind" replaced by what differs; "typical training bog" -> "median training bog" (collided
with the habitat name); the reference set (pooled) and axis named for "not an extrapolation";
the 132,390 cells located; "keep the class" and "strict cut" aligned with the Methods terms.
**Second pass:** answered a-c correctly (b only by going back to Methods, as decided). Fixed
(347 -> 336): "summer warmth (bio10)"; "less far" -> "lowers the score less"; "cool end" ->
"cooler" (medians differ by 0.6 °C); gdd10 is present-day; "place" -> "location".

**Not fixed, for JV:**
1. Table 4 gives 108 polygons as 19.2% (of all 563); the text gives 20% (of the 543 predicted
   raised bog today). Both readers tripped. Give Table 4 the same denominator, or drop the %
   from the lead and keep the count?

> Same denominator, use all 563.

2. The strict criterion exists only for cells, so "none by the strict one" in a sentence about
   polygons reads as polygons. A polygon-level strict count (polygon-mean score against the
   cut) would make the lead consistent with "polygons are the ecological unit"; it needs a
   small addition to `pl2_calibrationCheck.R`.

> Good idea, add.

3. Table 4 shows 30 polygons (5.5%) becoming other peatland under SSP1-2.6; Methods ("Which
   raised bogs persist") calls them "the few". Methods wording, for that section's table.

> I dont think "the few" is a problem for 5%, even if it is 30. (BTW I see 5.3%)

4. Static-predictor AUCs only in S9 Table (as decided); the second reader wanted a number for
   "lose much of their separation". Readers also asked why neighbouring bogs differ in gdd10
   (elevation?), which the text does not say.

> By neighboring you mean interleaved? Yes, most likely elevation, Norway has strong elvational gradients, but dont add this here.

5. gdd10 is defined only in the last Methods subsection, not under Predictors.

> Fine.

**Resolved (2026-12-11, after JV's answers):**
1. Denominator: all 563 polygons, as in Table 4 (108 = 19%). Text uses `n_polygons_scenario`;
   a guard ties it to Table 4's total.
2. Polygon-level strict criterion added: a polygon stays suitable if the mean of its future
   raised-bog score over its cells reaches the reference cut (0.58). Computed in
   `ms/make_figures.R` from `output/pl2/scenario_comparison_polygons.csv` (polygon means,
   production forest) and the cut in `scenario_comparison_criteria.csv`, so no pipeline
   rerun. Result: no polygon passes under either scenario (highest polygon mean 0.50 under
   SSP1-2.6, 0.36 under SSP3-7.0; today 532 of 563 pass, in-bag). Body now states the strict
   result in polygons; Methods defines the polygon version in one clause; S8 caption gives
   the polygon maxima. New `study_numbers` keys: `n_bog_strict_mild`, `n_bog_strict_harsh`,
   `polygon_pbog_max_mild`, `polygon_pbog_max_harsh`.
3-5. No change (JV). Item 3: 30 of 563 is 5.3% (the 5.5% above was of 543).

**No inline conditionals (JV, 2026-12-11):** the three `r if (...)` values in this section and
the Reliability clause were replaced by the word ("none") with guards (`== 0`) in the setup
chunk.

**Noticed, not changed:** S1 Fig's caption says 564 mapped raised bogs; Table 4 and this
section have 563 (one polygon has no class, presumably no screened cell). Worth one clause
in the caption or Methods.

## JV's direct edits (2026-12-11, commit da9c83f)

323 -> 265 words. Render clean; every inline value and cross-reference resolves. JV changed:
the lead now gives the count (108 / 563) and carries the @tbl-transitions / @fig-scenarios
pointers; the SSP3-7.0 persistence sentence and the "By predicted class / By score"
paragraph are cut; "none of them lie beyond the warmest training bog" replaces the
percentage (guard tightened from < 5% to == 0, value is exactly 0); the terrain and
palaeoclimate contrast is cut from the gdd10 sentence (S9 Table only).

**QC points for JV (reported, not changed):**
1. "lowers the score less" has no evidence in the body. The 98% does not show it (SSP3-7.0
   is 99%, "Projected change"); the evidence is the mean changes (-0.60 against -0.79),
   which went to the S6 caption. The "so" also reads as if the 98% implied it. Predates
   JV's edits, but the cut paragraph used to carry the scenario comparison next to it.
2. SSP3-7.0 persistence (3 polygons by class, none by score) is no longer in the body
   Results; it remains in Table 4, the Fig 6 caption and Discussion notes (v). C7 is
   about SSP1-2.6, so this may be fine; the guards on the SSP3-7.0 values now protect only
   the Discussion notes.
3. "Their climate, not their location": the body now gives only the climate half. That
   gdd10 survives 200 km held-out blocks does imply location is not doing the work, but
   only to a reader who has the Methods reason for held-out blocks.
4. Denominators in this section (JV's noted inconsistency, for later): 108 / 563 (all
   mapped polygons with a class; the 108 are among the 543 predicted raised bog today);
   strict "none" over the 543; offset and "beyond the warmest" over 564
   (`n_lyngstad_polygons`, includes the polygon without a class); score falls over 563;
   kept against lost bio10 over the 543 (lost includes the 30 that become other peat);
   gdd10 AUC kept against non-peat only. Fig 6 caption: 543.
5. "nine in ten mapped raised bogs reach today" is the cell-level definition of the cut; per
   polygon, 532 of 563 (94%) reach it today. True enough as written.

**Point 4 resolved (a4992c1):** one population, the 563 mapped polygons with a cell in the
projection domain, for every share of "the mapped raised bogs" in Results (the offsets were
already over 563; three labels said 564, now fixed; Methods says 563 of 564 once). Subsets
are named where used: the 543 predicted raised bog today (Fig 6, transitions), and kept
against become non-peat for the bio10 medians and the gdd10 AUC (same groups as
"Which raised bogs persist"). Strict criterion over all 563 (still none).

**Second round of JV's edits (c807f1d), section closed (2026-12-11).** 265 -> 267 words.
JV rewrote the score sentence ("Although SSP1-2.6 lowers the raised-bog scores less than
SSP3-7.0, ..."), which settles QC point 1's wording; a guard now checks the comparison
(mean polygon change, SSP1-2.6 above SSP3-7.0; values in the S6 caption). Points 2, 3 and
5: no change. Final: 536 -> 267 words (budget 250, guide only).
