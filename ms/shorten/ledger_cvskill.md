# Decision table: Results, "Cross-validated skill"

Status (2026-12-14): **closed (258 -> 217).** Decided by JV (all ok), applied, outside reader twice, JV's corrections to the warm-tail sentence. Originally 258 words (corrected count), budget 220 (a guide
only; the Results total is 1,675 against 2,400). Values below are from the current render
(`ms/ms.html`, 2026-12-14) and are there only to help with the decisions; the text lives in
`ms/ms.qmd`.

The section exists for **C5** (the projected loss is not an artefact of a model that
defaults to "absent" outside its training range: when warm data are held out, the forest
calls *more* cells raised bog). Its first paragraph also gives the overall skill a reviewer
asks for on the first read. Reasons for the two arms (why pairwise, why leave-one-partition-out
is quoted as production skill) stay in Methods ("Partitions and cross-validation arms", M9)
and are not repeated here.

Placement: **B** body, **S** Supplement (table named), **T** Table 2 only, **M** another
body section (named), **X** cut (said elsewhere).
**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Paragraph 1: overall skill

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| K1 | Lead: "Held-out skill depended on how much the training set resembled the production model (Table 2)." | B, rewritten to lead with the finding (the production-size arm's skill), not with the arm comparison | The arm comparison is a property of the design, which Methods explains; the reader wants the number first | ok |
| K2 | Leave-one-partition-out: macro AUC 0.78, 59% of raised bogs recovered at a false-positive rate of 0.32 | B | The skill estimate for the production model; a reviewer asks for it first. Macro AUC glossed in a clause ("mean of the three one-vs-rest AUCs") since the section is read on its own | ok |
| K3 | Pairwise: median 4,337 training cells (5% of the production set), macro AUC 0.72, 33% recovered | T, one clause in the body ("lower in the pairwise arm, trained on 5% of the cells; Table 2") | Table 2 carries the numbers. The reader needs only the direction and its reason in a word, because the next section's curves are fitted on this arm | ok |
| K4 | "The pairwise folds have both less training data and a longer extrapolation distance, so we quote the leave-one-partition-out arm as the estimate of production skill" | X | A reason, given in Methods (M9 says so in almost the same words). Reasons once, in Methods | ok |
| K5 | Raised bogs recovered on both data blocks (81% in Norway, 43% in Europe) | B, one clause | Not needed by a claim, but the projection is read in Norway and a reviewer asks how well the model does there. Both numbers stay, or the Norwegian one looks selected. S3 Table has the split already | ok |
| K6 | Norwegian other peatland recovered less well (13% against 83% in Europe), plausibly because European peatland is flatter (70% against 22% of other-peatland cells below 1° slope) and slope is the most important predictor (S1 Table) | S: a note under S3 Table (which already holds the per-block recall); the two slope shares move with it | `claims.md`, "Text that supports no claim": a real finding, but no claim C1–C7 depends on it. The Discussion stub no longer lists it. The S() keys `otherpeat_flat_share_*` stay and are read in the S3 Table note | ok |
| K7 | "This weakness lies on the flat-versus-steep axis, not on the climatic axis the study turns on." | S, with K6 | It answers a worry K6 raises; without K6 in the body there is no worry | ok |

## Paragraph 2: the held-out warmest partition (C5)

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| K8 | Lead: "Beyond the temperature range of the training bogs the model was asymmetric." | B, rewritten | "Asymmetric" names no direction and is not defined (the Methods sentence on signed offsets uses the idea, not the word). Lead with the question the test answers: what the forest does with climates warmer than any raised bog it has seen | ok |
| K9 | Warmest partition held out: 4,589 test cells warmer than every training bog, none a raised bog; 68% called raised bog (pairwise: 31%) | B | C5's evidence. Keep both arms: the effect in the production-size arm is the claim, the pairwise value shows it holds in the arm the next section's curves come from | ok |
| K10 | "The forest, asked about a climate warmer than any raised bog it has seen, does not withdraw the raised-bog label; it extends it." | B | C5 in plain words. The next section (R5) says it again ("thus extends the raised-bog label rather than withholding it, consistent with the held-out warmest partition above"): when R5 is read, that sentence can shrink to a back-reference | ok |
| K11 | "The projected loss reported below is therefore not an artefact of a model that defaults to absence outside its training range." | B | C5's headline; the reason the paragraph is in the paper | ok |

## Table 2

| # | Unit | Prop. | Reason | JV |
|---|---|---|---|---|
| T1 | Table 2 and caption (not counted in the budget) | T, unchanged except: "FPR" in the column head spelled out ("False-positive rate, raised bog"), abbreviation rule | The outside reader checks it anyway | ok |
| T2 | Format: the prose gives recall as a percentage and the false-positive rate as a proportion (59% at 0.32); Table 2 gives both as proportions | B: both as percentages in the prose, so that "59% of raised bogs" and "32% of non-bog cells" read the same way; Table 2 unchanged | The two are shares of the same kind (Methods defines the false-positive rate as "the share of non-bog cells predicted raised bog"), and K9 already writes it as a percentage (68%). R5 writes false-positive rates as proportions: align there when R5 is read | ok |

## Terms the section uses

| Term | On the list? | Handling |
|---|---|---|
| leave-one-partition-out, pairwise arms | yes | Methods defines them; no gloss here |
| recall | yes | Methods defines it; Table 2 caption repeats it |
| macro AUC | AUC yes; "macro" no | One clause at first use (K2) |
| false-positive rate | not on the list, plain words | Methods and Table 2 caption define it |
| production model, production skill | no | Used throughout Methods ("The model"); plain enough. If the outside reader stumbles, gloss once as "the model fitted to all training cells" |
| data block | no | Methods term (Norway / Europe); write "in Norway and in Europe" instead |
| partition | no | Methods term (five groups along bio10); keep |

**Order (proposed).** K2, K3, K5 (overall skill, one paragraph) -> K8–K11 (the held-out
warmest partition). Expected length about 170–200 words before the reading tests.

## Cold-read questions (for JV, optional)

1. Why is the leave-one-partition-out arm, not the pairwise arm, quoted as the model's skill?
   (Expected: it trains on almost all the data, like the production model; the reason is in
   Methods, so this tests whether the Results still let the reader find it.)
2. What did the forest do with cells warmer than every training bog, and why does that
   matter for the projected loss?
3. How well does the model recognise raised bogs in Norway, where the projection is read?

## JV's decisions (2026-12-14)

All rows ok. Rewritten in cbe62a3 (258 -> 158).

## Outside reader (2026-12-14, first pass)

Understood both paragraphs; answered (b) from the Results, (a) only from Methods (as
intended: reasons once, in Methods), (c) partly (arm not named). Fixed in f9ab849:
- **"warmer than every training bog, none of them a raised bog" read as wrong.** In the
  fold that holds out partition 5, its 373 bogs are warmer than every bog the fold trained
  on, so the reader expected bogs in that set. The slice (`envelope_side == "above"`,
  `pl2_partitionDataByTopFeature.R`) is cells warmer than the warmest raised bog in the
  *whole training frame*. Now said so, and that every raised-bog call there is wrong.
- "the size of the production model's" -> "four of the five partitions and so on nearly
  as many cells".
- "5% of the cells" -> "5% of the production model's cells" (one partition each).
- Per-block recall: arm named; "recovered in both" (43% is under half) -> "higher in
  Norway than in Europe".
- "non-bog" spelled out as other peatland and non-peat.
- "The decisive test" -> "The test that bears on the projection".
- S3 note: "envelope rows" (the word appears nowhere else) -> plain description.

Counts: 158 -> 193.

**Open, for JV (not changed):**
1. A 32% false-positive rate with raised bogs a small minority of cells means most cells
   called raised bog are wrong; the text does not say so. That is the balanced learner's
   operating point (Methods, "The model"). Proposed: leave; the Discussion (ii) uses the
   lean towards raised bog as the argument.
2. Pairwise raised-bog recall (0.33) is about what three balanced classes give by chance,
   so "lower" understates it; its AUC (0.72) is not chance. Proposed: leave (Table 2 shows
   it; the next section reads the pairwise arm by bin).
3. Reviewer question: if the forest extends the label into warm climates, what drives the
   projected loss? Answered by R5/R6 (warm-bin AUC, the non-peat verdict) and Discussion
   (ii), not here. Proposed: leave.
4. Norwegian other-peatland recall (13%) is now only in the S3 note (JV decided, K6); the
   reader called it a serious weakness for a model read in Norway. Flagged for the
   Discussion.

## Outside reader, second pass (2026-12-14)

Summaries right; (b) from the Results alone; (a) half from the Results, as intended.
Fixed:
- **Per-block recall without the false-positive rate read as selective**: S3 Table gives
  Norway 81% recall at a 52% false-positive rate (Europe 43% at 20%). Both now in the
  body, framed as the forest calling raised bog more readily in Norway.
- Production cell count stated (95,064, Table 1), so "nearly as many" can be checked.
- "Skill was lower in the pairwise arm" -> "Macro AUC and recall were lower" (its
  false-positive rate is lower too).
- Warm slice: "the held-out partition included".
- S3 Table arm label "Leave-one-out" (read as leave-one-cell-out) -> "Leave-one-partition-out".
- Checked, not a bug: the two pairwise envelope rows share a median training size (3,502);
  the middle two of the four training partitions are the same in both.

Counts: 193 -> 221.

**Open, for JV (not changed), adding to the first pass's list:**
5. Norway: 52% false-positive rate with 13% other-peatland recall suggests Norwegian other
   peatland is mostly called raised bog. The reader expected this said in the Results;
   the S3 note gives only the slope explanation. Bears on the Norwegian map and on point 4.
6. The implication that over-calling raised bog in warm climates makes the projected loss
   conservative is not stated here (Discussion ii). Proposed: leave to the Discussion.
7. The cold side (false-positive rate 0.00 below every training bog, S3 Table) is the
   asymmetry Methods uses for the signed offset; the Results do not mention it. Proposed:
   leave.

## Cold-read questions

Not answered (JV closed after corrections).

## JV's corrections and closing (2026-12-14)

The warm-tail sentence (C5's evidence) took three rounds after the outside reader:
- "the held-out partition included" contradicted "contained no raised bog" (it named the
  reference bogs, not the cells) -> split and simplified (4a6d8af), still contradictory
  (113ba11 rewrote it around the cells).
- "contains the warmest raised bog ... and cells warmer still" read as if one bog was in
  the partition -> "holds the warmest fifth of the raised bogs (372 cells) and, beyond the
  warmest of them, 4,589 cells of the other two classes" (f84296f). No guard: the warm
  slice is defined as beyond the frame's warmest bog, so it is bog-free and in the
  open-ended top partition by construction; 372 is read from `tbl_partitions.csv`.

**For the Methods pass (M9):** "five equal groups of 373" is not exact: 1,864 bogs split
as four groups of 373 and one of 372 (partition 5).

Open points 1-7 above were not taken up; point 5 (Norwegian other peatland called raised
bog) is left for the Discussion.

Closed at 217 words. Results total 1,634 against 2,400.
