# Decision table: "Projection and reliability mapping" (M1)

Status (2026-12-14): **closed.** 610 -> 409 words after the cut, 498 after the reading tests,
457 after JV's edits (1baff0e: cut the scenario-comparison sentence and the "outside the
training data" clause) and the footprint sentence split at JV's request (6379f2d). Budget 250.

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. Section 4 decisions apply: reasons may also
appear in Results (not policed into Methods only).

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| P1 | Production forest (all n cells) applied to every screened 250 m land cell of mainland Norway (n cells), current climate and each 2071-2100 scenario, giving three class-probability layers per scenario | C1 | B | What was projected, and where | class-probability layer -> "three class scores" (The model defines "score") | ok |
| P2 | Definition of land: cell centre in a land-resource map polygon other than sea or unmapped | - | S (S1 Text) | *How*; the reader needs only "land cells" | | ok |
| P3 | Lakes, glaciers, built-up land and cropland that fail the screen are outside the projection as they are outside the training data; areas in S6 and S8 Tables are of the screened domain | C1 | B (first half, one clause); S (the table pointer, into the S6 and S8 notes) | Why the domain is screened is design decision 3; where areas apply belongs with the tables | | ok |
| P4 | "Neither scenario enters the fit, so the two projections differ only in the climate they are given" | C7 | X | Self-evident once P1 says one forest is applied to each scenario's climate | | ok |
| P5 | Polygon summary: n of N polygons (one has no screened cell); mean of each class score over the polygon's cells; predicted class before and after; change in raised-bog score | C1, C2 | B | Defines the unit every Results number at the mapped bogs uses; the 563-of-564 denominator matters | | ok |
| P6 | Polygons' cells are training cells, so their present-day scores are in-bag, restate the fit, and the present-day class is a starting point, not evidence the model is right | C1 | X | Results "Projected change" (closed) says it in plain words in its second sentence; the reason for using a second forest (P10) still needs "these cells are training cells", which P9 carries | in-bag (not allowed) | ok |
| P7 | Polygons predicted raised bog today (and cells, in S6 Table) followed to their class under each scenario | C7 | B, merged into P5 | The comparison of scenarios starts from these polygons | | ok |
| P8 | Lenient criterion: change of class. Class decided at equal priors, so a cell stays raised bog while its score beats the other two, possibly at scores below most mapped bogs | C7 | B | The *why* of the second criterion; C7 is a range between the two | equal priors -> plain words ("the most probable of the three scores, with the classes balanced in training"; The model already says this) | ok |
| P9 | Strict criterion: future score at least the 10th percentile of the score at the mapped bogs today (value); a polygon if the mean over its cells reaches it; like a percentile training-presence threshold [cite] | C7 | B | Defines the strict end of C7; the citation tells the SDM reader it is a familiar rule | percentile | ok |
| P10 | The reference scores are out-of-bag, because every mapped bog cell in the domain is a training cell (n; cells failing the screen are outside both) | C7 | B (that the reference scores come from trees that did not use the cell, and why); S (the count) | A reviewer will ask why scores at training cells are a fair reference | out-of-bag -> plain words, not added to the list | ok |
| P11 | Why a second forest: the balanced sample draws nearly every raised-bog cell into every tree, so a cell's out-of-bag score rests on about n of 1,000 trees, some on none | C7 | S (S8 Table note, which already names the forest) | *How*; specialist question | | ok |
| P12 | The second forest: same data and settings, n trees, about n out-of-bag trees per bog cell, differs from production only by Monte-Carlo error | C7 | B (one clause: "a larger forest with the same data and settings"); S (tree counts, Monte-Carlo) | The body needs only that the reference is from an equivalent forest | Monte-Carlo (S only) | ok |
| P13 | The second forest supplied these scores alone; the projections average all production trees and have no shortage; a forest that size would be costly to apply across Norway | - | S (S8 Table note, with P11) | Answers "why not project with it", a specialist question | | ok |
| P14 | The same out-of-bag scores compare the present-day map with the survey footprint, where raised bog is mapped completely | C1 (caveat, ex-C8) | B (one clause) | Results "Projected change" quotes the about-100-fold over-call; its Method must be in the body | | ok |
| P15 | Pointer: persistence under both criteria and its dependence on the cut in S8 Table | C7 | B (pointer, merged into P9) | | | ok |
| P16 | Per projected cell and scenario: signed bio10 offset from the production training bogs (median value), dissimilarity index, and cross-validated recall and false-positive rate interpolated from the offset bins | C6 | B | Defines the reliability layers that Results "Reliability" and @fig-reliability read | bio10, offset, DI, recall (all allowed) | ok |
| P17 | Cells beyond the outermost bins inherit the end bin's values; cells beyond the applicability threshold are flagged | C6 | B (one clause each) | The caption of @fig-reliability (B) reads "the coldest bin's [recall] over the mountains", which is the end-bin rule; the mask is decision 5 | | ok |

**Terms not on the allowed list:** *out-of-bag* and *in-bag* (rewritten in plain words, not
added); *percentile* (common in SDM papers, propose keeping it without adding it to the list);
*Monte-Carlo* (Supplement only).

**Inconsistency found while reading (fix with the rewrite):** this section says cells beyond the
applicability threshold "are flagged"; the caption of @fig-reliability says they "carry no estimate". Proposed:
the Methods say what the caption says (no expected recall or false-positive rate is assigned).

**Expected length:** about 250-300 words after the cut (P2, P4, P6, P11-P13 out; P3, P10, P12
shortened). The reading tests usually add 30-50%.

## Where the text is

Only in `ms/ms.qmd` (section, S1 Text, S6 and S8 Table notes); this file holds decisions,
not text. To see what the decisions did: `git diff df60f3d -- ms/ms.qmd` (the commit after
the decided table).

**Departures when applying it:**
- P17: the reliability raster keeps a value beyond the threshold and a separate flag layer
  (`R/pl2_mapReliability.R`); only the figure blanks it (`ms/make_figures.R`). The text now
  says the cells "are flagged, and no skill is read there", which is true of both.
- P11-P13 went to the S8 Table note verbatim (to be edited with the Supplement); the P10 count
  went there too. P2 went to a new *Projection domain* paragraph at the end of S1 Text.
- Length: 409, not the expected 250-300. The kept units (P1, P5, P8-P10, P16-P17) are
  long by nature; the inline values and the TODO citation each count as words.

## Outside reader (step 4)

**Round 1** (on 409 words; 3 questions answered, (a) only by inference). Fixed (906bdb5): why
the class is lenient (a winning score can be just above a third); that the strict criterion
keeps a subset of the lenient one (setup guard: reference cut > 0.5); unfinished polygon
clause; one S8 Table pointer instead of two; why the reference forest has more trees; what
the footprint comparison measures; recall and false-positive rate from the pairwise curves,
interpolated linearly between bin median offsets (as `R/pl2_mapReliability.R` does).

**Round 2** (on 470 words; all 3 answered, (a) "sure"). Fixed: the footprint sentence said
"the same scores" with no setup; it now says the out-of-bag scores replace the present-day
scores at the training cells in that comparison (as `R/pl2_calibrationCheck.R` does). Added
that future scores need no correction (a cell's future climate is not training data), which
the reader raised as a doubt about the strict test. "Training bogs" -> "pooled training bogs".

**Open, not taken up:**
- The reader did not know that the skill curves are recall and false-positive rate: the
  excerpt of "Skill as a function of warming" (M10) names "skill per bin" and the AUC.
  **For M10:** say the curves are recall, false-positive rate and AUC per bin.
- "Change in the raised-bog score" read as possibly not a plain difference (the score is
  "not a probability"); minor.

**Length:** 498 is twice the budget guide and above the pilot's 1.3-1.5 x. The reading tests
added 89 words, mostly answering *why* (lenient criterion, larger forest, future scores).
Candidates if JV wants it shorter: the footprint sentence (Results already says the
over-call; it could become a clause pointing to S6 Table), and the last sentence of P1 (the
scenario comparison starts from polygons predicted raised bog today, which Results also says).

## Cold-read questions for JV (step 4)

1. Why does the paper use two criteria for loss, and which one gives the larger number of
   persisting bogs?
2. Where do the reference scores for the strict criterion come from, and why not from the
   production forest's own scores at the mapped bogs?
3. What does a cell in the mountains, colder than any offset bin, get as its expected recall?
