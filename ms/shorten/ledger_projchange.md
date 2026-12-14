# Ledger: Results, "Projected change at the mapped raised bogs" (R6)

Status (2026-12-14): **closed (253 -> 231).** Under budget (253 words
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

  > JV: yes change.

## Cold-read questions (for JV, optional)

1. Why is the share of polygons predicted raised bog today (543 of 563) not evidence that the
   model is right? (Expected: they are training data; the test is the footprint check.)
2. What do the lost raised bogs become, and why does it matter? (Expected: non-peat, not
   other peatland: they leave peatland climate, C2.)
3. What does the Norway-wide map show, if not raised bog? (Expected: raised-bog-like
   climate, about 100 times the mapped area in the footprint.)

## Outside reader, first pass (2026-12-14)

Summaries right; (a) and (c) from the section, (b) the fact yes, why it matters guessed.
Fixed:
- "A test ... follows below" sent the reader looking for a paragraph; the test was a
  trailing clause. Now points to "the footprint comparison at the end of this
  subsection", and that sentence opens with how the cells were scored.
- Two 96%s (polygons predicted today, in-sample; mapped cells recovered, out-of-sample)
  read as one result: the polygon percentage dropped (543 of 563 stays).
- "Trees that did not see it" -> "the trees of the forest that were grown without it
  (Methods)"; does it cover the 117,562 cells too? Now it qualifies the whole comparison.
- Norway-wide shares did not name the scenario -> "under SSP3-7.0".
- "Land-use screen" undefined here -> what it leaves out, in a parenthesis.
- "Raised-bog-like climate" asserted before the 105x that justifies it -> the assertion
  now closes the paragraph, after the numbers ("therefore").
- Table 2's SSP1-2.6 column vs "milder scenario in the next subsection" -> the pointer
  now names the column.
- Own fix: "other controls ... such as hydrology and topography" was wrong (terrain is a
  predictor) -> "such as local hydrology".

Counts: 280 -> 295 (budget 280; Results 1,772 against 2,400).

**Open, for JV (not changed), adding to the list above:**
2. Why the non-peat direction matters is left to Discussion (i) and Methods ("Why three
   classes"); the reader guessed. Proposed: leave (Results do not repeat reasons).
3. Reviewer questions, proposed for the Discussion, not this section: is non-peat a real
   verdict or what the forest outputs beyond its warm edge (answered by R4/R5 and
   Discussion ii); does the pooled data hold warm other-peatland cells, so that a shift
   to other peatland was possible at all; what non-peat means for an existing peat body
   (Discussion iii); why 20 mapped polygons are not predicted raised bog today; is 24%
   of Norway as other peatland plausible against mapped mire cover; what a score drop of
   0.86 means under balanced scores; is the polygon mean sensitive to polygon size.

## Outside reader, second pass (2026-12-14)

Summaries right; (a), (b) and (c) from the section ((c)'s "scored without its own trees"
on rereading). Fixed:
- "Each cell scored only by the trees ... grown without it" hung off "mapped raised bog"
  and read as applying to bog cells only -> its own sentence ("we scored every cell ..."),
  then "Scored this way, the cells predicted raised bog today include ...".
- The test was read as pass/fail and the 105x left it unclear which -> the pointer now
  says what is tested ("how well it finds raised bogs").
- "99% of the polygons": of 563 or 543? -> "of the 563 polygons".

Counts: 295 -> 306 (budget 280; Results 1,783 against 2,400).

**Open, for JV (not changed):**
4. 543 of 563 (about 96%) and 96% of mapped cells still invite a comparison; they are
   different units and different tests. Proposed: leave (no percentage on the polygons).
5. The 20 polygons not predicted raised bog today (12 non-peat, 8 other peatland) are in
   Table 2 but not the text. Proposed: leave.
6. Is the shift to non-peat an extrapolation, and does R4/R5 make it conservative? The
   section does not link back; "Reliability" and Discussion (ii) do. Proposed: leave.
7. Does "without the lakes, glaciers ..." apply to the map too? Yes (Methods); left.

## JV's edits (715af36) and requests (2026-12-14)

- JV cut the forward pointer to the footprint test ("not a test of the model's skill").
- Open point 1 (JV: yes): Fig 5 legend now "raised-bog score" and "predicted class"
  (`ms/make_figures.R`; only the Fig 4/5 projection block rerun, which rewrote
  `fig_projection.png` and `tbl_domain_class_share.csv`, the latter unchanged).
- "The map therefore shows ... not in the model" moved verbatim to Discussion point (v).
  The section now ends on the footprint numbers.
- Newly suitable area, as the TODO asked (TODO removed): one sentence from a new table,
  `tbl_domain_transitions.csv` (current x 2071-2100 SSP3-7.0 class per 250 m cell of the
  domain, `ms/make_figures.R`). 9,671 cells (604 km^2), 98% of the future raised-bog
  cells, 94% of them other peatland today. Guards: "mostly" (> 50%) and "nearly all"
  (> 90%). Not said: where they lie (the map suggests inland south-east, the cold flank
  of the notebook's 2026-06-05 framing); the SSP1-2.6 figure (no SSP1-2.6 layer in the
  projection raster read here).

Counts: 306 -> 257 (Results 1,734 against 2,400). Rendered to HTML: no unresolved
references.

## Newly suitable sentence, second round (JV, 2026-12-14)

JV read it against Table 2 (no mapped polygon becomes newly suitable): the sentence did
not say it was about all cells of the domain, not the mapped polygons. Reworded, scenario
named; no nearest-bog distance (JV). Guards now "mostly" (> 50%) for both shares.
Checked, not in the text: 82% of the newly suitable cells are inside the survey
footprint, median about 20 km from a mapped raised bog.

**Why Fig 5D hardly shows them:** the display averages the class probabilities over
2 km (8 x 8 cells), then takes the most probable class. The 9,824 future raised-bog
cells are scattered over 1,400 display cells (median 3 of 64 per display cell), so only
60 display cells come out raised bog (current: 2,587). Proposed: say so in the caption.

Counts: 257 -> 262.

## Newly suitable sentence, third round (JV, 2026-12-14)

No double negative (JV): the sentence now gives where the 9,824 future raised-bog cells
come from, other peatland (92%) and non-peat (6%) today. Guard: the 2% already raised
bog today, which the sentence leaves out, stays under 5%. Fig 5D option 2 prototyped
(scratchpad, not in `ms/`): "any 250 m cell is raised bog" per 2 km block, and the share
of raised-bog cells per block. JV chose the any rule for C and D (below).

Counts: 262 -> 248.

## Fig 5 C-D: any rule (JV, 2026-12-14)

C and D now show a 2 km block as raised bog if any of its 250 m cells is predicted raised
bog, else its most probable class from the averaged scores (`ms/make_figures.R`, Fig 4
block; only that block rerun). Caption says so, and that the raised-bog area is
overstated in both panels. Text counts unchanged (captions are not counted).

## JV's edits (f73566c) and closing (2026-12-14)

JV's edits: paragraph break before the Norway-wide shares; the newly suitable sentence
reordered ("Of the ... under SSP3-7.0"), which was swept into 088a900.

The footprint comparison cut from the section (JV: the skill sections are the model
evaluation as designed; calling the footprint a "test" distracts). Its role in the
section, warning that the Norway-wide shares are not raised-bog area, is kept as a clause
on the raised-bog shares ("today's is about 100 times the mapped raised-bog area in the
survey footprint; S6 Table"). The 105x stays in the S6 Table note and Discussion (v); the
Methods sentence on the footprint comparison stays for both. "Not a test of the model's
skill" -> "not a test of the model (that is the cross-validation above)".

Cold-read questions not answered (JV closed after edits). Rendered to HTML: no unresolved
references.

Closed at 212 words. Results total 1,689 against 2,400.

## Reopened: the transition sentence (JV, 2026-12-14)

JV: the SSP3-7.0 sentence (score change, class transitions, three references and the
SSP1-2.6 pointer in one) was too long to follow. Split into: the transitions first
(non-peat, other peatland and the 3 still raised bog, the C1/C2 numbers); the non-peat
sentence unchanged; the score change in its own sentence ("by a median of 0.86 on its
0-1 scale"); the SSP1-2.6 pointer as a short sentence of its own.

Counts: 212 -> 215. Results 1,692 against 2,400. Closed again.

## Reopened: the Norway-wide sentence (JV, 2026-12-14)

JV: the parenthetical on raised-bog-like climate, placed between the raised-bog and the
other-peatland shares, made "and other peatland from 24% to 16%" hard to follow. The
shares now stand alone ("and that of other peatland"); the warning is its own sentence
("In the survey footprint, the cells predicted raised bog today cover about 100 times the
mapped raised-bog area (S6 Table), so these shares are of raised-bog-like climate, not of
raised bog").

Counts: 215 -> 229. Results 1,706 against 2,400. Closed again.

## JV's last edit and closing (2026-12-14)

JV reworded the origin sentence ("their predicted class today is 92% other peatland and
6% non-peat"). Rendered to HTML: no unresolved references.

Closed at 231 words. Results total 1,708 against 2,400.
