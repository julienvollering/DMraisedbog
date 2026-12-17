# Decision table: "Area of applicability" (M4)

Status (2026-12-17): **closed.** 307 -> 248 after the cut, 298 after two outside-reader
rounds, 176 after JV moved paragraph 2 to S1 Text, 178 after JV's edits (28502f7). Budget
120 (a guide only; Methods is 4,311 against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. The section exists for **C6** (the
projection is well supported by cells of the two other classes but is an extrapolation
with respect to raised bogs). The claims list's note for C6: cite Meyer for the method and
keep only what departs from it.

What departs from @meyerPredictingUnknownSpace2021, and so must stay in the body:
1. **Climate predictors only** in the distance (terrain and palaeoclimate cannot register
   projected change).
2. **Raised-bog-class importance** as the weights, not the overall importance.
3. **The threshold is taken from the pairwise arm**, the calibration data of the skill
   curves, not from the production model's own cross-validation.
4. **The index is a mask only**; skill is read on the signed offset, not on the index.

What the rest of the paper already carries, so this section need not:
- Study system, design decision 5: "A multivariate dissimilarity index is used only as an
  applicability mask" (M14, not yet cut).
- Skill as a function of warming (M10): why the offset is signed.
- Projection and reliability mapping (M1, closed): every projected cell gets its index;
  cells beyond the threshold are flagged and no skill is read there.
- Results "Reliability" (closed): "which measures closeness to training cells of any class",
  and the threshold value is in the Fig 6 caption.
- S1 Table: for each predictor, whether it is dynamic (enters the distance) and its
  raised-bog-class importance, so the static share can be read off it.
- Software: FNN for the nearest neighbours; randomForest and glmnet as checks on the
  importance behind the weights.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## One paragraph

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| A1 | "Warming along one axis is not the only way a projected cell can differ from the training data." | C6 | B, merged with A11 (why the index, and what it is used for, in one opening) | The *why* of the section; A11 says the same thing from the other end | | ok |
| A2 | We computed the dissimilarity index of Meyer: Euclidean distance from a cell to its nearest training cell in standardised, importance-weighted predictor space, divided by the mean distance between training cells | C6 | B, cited; definition kept in plain words | Allowed term, after definition; the reader needs to know it is a distance to the *nearest* cell, which is what makes A3 true | dissimilarity index | ok |
| A3 | The index does not distinguish classes: a cell is close if it is close to training cells of any class | C6 | B, as a clause of A2 | The half of C6 the index supports ("well supported by cells of the two other classes"); Results repeats it as a reminder | | ok |
| A4 | Weights and standardisation frozen once from the pooled training frame, reused for every fold and for the projection | C6 | B, one clause | A reviewer asks whether the fold distances and the projected distances are on one scale | | S |
| A5 | Weights: raised-bog-class permutation importance (randomForestSRC's out-of-bag "anti" importance), median over five balanced forests with different seeds | C6 | B "weighted by the permutation importance for the raised-bog class"; S the "anti" variant, the five seeds and the median (S1 Text, new *Dissimilarity index* paragraph) | Departure 2 stays; package variant and seeds are *how* | | ok |
| A6 | Standardisation: the frame's mean and standard deviation of each predictor | C6 | S (S1 Text, same paragraph) | *How*; "standardised" in A2 is enough for the body | | ok |
| A7 | Why the raised-bog column: the balanced sample puts raised-bog cells out of bag in few trees, so the overall importance is driven by errors between the two abundant classes and measures peatland vs non-peat more than raised bog vs the rest | C6 | B the reason in one clause (the weights should stress what separates raised bog from the rest); S the out-of-bag mechanism | The *why* of a departure stays; its mechanism is for the specialist | | ok |
| A8 | Only the 32 climate predictors entered: terrain and palaeoclimate are identical in both scenarios, cannot register projected change, and would only dilute the distance | C6 | B | Departure 1, with its reason | | ok |
| A9 | Static predictors carry `static_share` of the importance mass | C6 | S (S1 Text, same paragraph; the inline value moves with it) | Supports A8's "would dilute" for a reviewer; S1 Table holds the per-predictor numbers | | ok |
| A10 | Threshold: the Tukey upper fence of the pairwise arm's held-out distances, as in the original method | C6 | B, without "Tukey": "the outlier threshold of the original method (upper quartile plus 1.5 times the interquartile range)" | Readers need what the threshold is; "Tukey upper fence" is not on the allowed list | | ok |
| A11 | Why the pairwise arm: its held-out cells are the calibration data of the skill curves, so a cell inside the fence is no more dissimilar from its training data than the cells on which its skill was measured | C6 | B, shortened | Departure 3, with its reason; it is what ties the mask to the skill curves | pairwise arm | ok |
| A12 | "The index was used only as a mask; expected skill was read on the signed temperature offset." | C6 | B, merged into A1 | Departure 4; once, at the opening | offset | ok |

**Terms not on the allowed list:** *Tukey upper fence* (A10: written out); *out-of-bag*,
*"anti" importance* (A5, A7: to S1 Text). No term is added to the list.

**Not in the text, not proposed (JV's call):** @velazcoHowFarCan criticises
importance-weighted distances as model-dependent (`claims.md`, C6 context, with JV's reply:
an unweighted distance depends on arbitrary variable choice and scaling). A reviewer who
knows that paper may ask; a clause here or a sentence in the Discussion could answer it.

> JV: Leave it. I dont really buy the Velazco argument, and we wont waste words on it unless a reviewer asks.

**Expected length:** about 150-180 words after the cut (A5-A7, A9 mostly to S1 Text; A1
merged with A12; A10 and A11 shortened). The reading tests usually add 30-50%, so about
200-250 at close.

**Supplement moves:** S1 Text gets a new *Dissimilarity index* paragraph (after *Random
forest settings*): the "anti" importance, five seeds and median (A5), the standardisation
(A6), the out-of-bag mechanism (A7) and the static share with its inline value (A9). Moved
verbatim first, edited later.

## Cold-read questions for JV (optional)

1. What can the dissimilarity index tell you that the temperature offset cannot, and why is
   no skill read from it?
2. Why do terrain and palaeoclimate stay out of the distance?
3. Why is the threshold taken from the pairwise arm?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

**Departures when applying it:**
- A4 (JV: S) went to S1 Text verbatim, with A5-A7 and A9, as a new *Dissimilarity index*
  paragraph before *Projection domain*. A9's sentence was reworded to stand alone.
- Velazco: left unanswered (JV).
- Length: 248 after the cut, not 150-180.

## Outside reader (step 4)

**Round 1** (248 words; (a) fairly sure / guessing on why no skill is read from the index,
(b) and (c) sure). Fixed: "area of applicability" never defined; "as a mask only" did not
say what happens to flagged cells or why skill is read on the offset; "does not distinguish
classes" read as a confessed flaw, unlinked to anything; permutation importance unknown
(glossed); "both scenarios" read as present/future or the two SSPs (now "under future
climate"); "the production model's cross-validation" was an undefined name (dropped). Moved
to S1 Text: projected cells are measured against the whole training frame. A first fix ran
to 342 words; rewritten to 279.

**Round 2** (279 words; (a) fairly sure but **misread**: it took the class-blindness as
*the* reason no skill is read from the index; (b), (c) sure). Fixed: the index's lack of
direction and class-blindness now lead into "therefore only a mask" and the offset "from the
training bogs" (the intended reason: the index cannot place a cell relative to the training
bogs, the offset can); the threshold sentence's buried subject, and "their training cells"
(now "the training cells of their fold"); "raised-bog accuracy" (now raised-bog cells
misclassified); what a flagged cell carries (no skill estimate). S1 Text now also says the
mean distance between training cells is frozen (checked in `R/functions.R` and
`pl2_mapReliability.R`): the pairwise fence and the projected distances are on one scale.
279 -> 298.

**Open, not taken up** (reviewer-level): the pairwise distances are to one partition's
cells, the projected ones to the whole frame, so the fence may be lenient (the scale is the
same; S1 Text says what each is measured against); cells inside the area get bio10-only
skill even if novel on other axes (the design); leaving terrain out assumes Norway's terrain
is covered by the training data; how many cells the mask removes (Results "Reliability"
gives it); "palaeoclimate" as a predictor (introduced in Predictors).

## Paragraph 2 to S1 Text (JV, 2026-12-17)

JV: the whole second paragraph (the three departures and their reasons) to the Supplement,
since the mask removes so little that it barely features in the Results. Moved verbatim to
the head of S1 Text's *Dissimilarity index* paragraph (its own "(S1 Text)" pointer
dropped); the body keeps one clause naming the three departures, with a pointer, so that a
reviewer who knows the original method sees that "hardly leaves the training data" was
measured on the climate-only version. 298 -> 176. The S1 paragraph now repeats itself a
little (the raised-bog weights and the static predictors each appear twice); to be edited
in the Supplement rewrite.

**Render:** clean; the static share in S1 Text renders (29% of the raised-bog-class
importance).

## JV's edits (28502f7)

176 -> 178. The body clause became "We adapted the calculation of the index to our case:
computing it on the climate predictors only, weighing these by raised-bog importance, and
taking the threshold from the pairwise arm (S1 Text)". Dropped "therefore" from "The index
served only as a mask". Reported to JV, not changed: "weighing" (to weigh = to measure the
weight of) where "weighting" is probably meant. JV's cold read not answered.

**Render:** clean apart from the PLOS template's "Only two paragraph are allowed in
supplementary section div", which predates M4 (14 at 22f649e, 15 now: one per paragraph of
S1 Text); the PDF is produced and S1 Text appears in full.
