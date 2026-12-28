# Decision table: "Partitions and cross-validation arms" (M9) and "Skill as a function of warming beyond the training bogs" (M10), together

**Superseded 2026-12-28 by `ledger_skillgradient.md`** (the skill revision rewrote this text).

Status (2026-12-21): **draft, for JV.** Considered together at JV's request (one ledger).
Before: M9 296 + M10 262 = **558** words; guide budgets 200 + 200 = 400 (guides only;
Methods is 3,983 against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident), **M** moved between M9 and M10. Claims are those in `claims.md`. Both
subsections serve **C5** (the forest extends the raised-bog label into warmer climates; it
does not default to absence) and **C6** (the skill that can be attached to the mapped bogs
is the warm bin's, with a wide interval).

**Why together.** The two subsections split one argument across a heading: M9 says *why*
the pairwise arm calibrates the skill curves ("every bin of the offset axis below is scored
by several of the five forests") before the bins exist, and M9 and M10 each say that the
pairwise skill is not the production model's (M9: "its skill is not the production
model's"; M10: "not an estimate of the production model's skill"). Proposed: M9 says
*what* the partitions and the two arms are and what each arm is used for, in one sentence
each; M10 says everything about the curve (axis, bins, metrics, intervals, why pairwise,
how to read it). Two subsections are kept (heading level unchanged), so the cross-references
from Results and S1 Text still point to the right place.

What the rest of the paper already carries, so these subsections need not:
- *Study system*, design decision 4: partitions and skill curves are both cut on bio10, the
  axis the projection travels, the same axis the absence draw is stratified on.
- Results, *Cross-validated skill* (R4): the warmest partition's size and the cells beyond
  the warmest bog; LOPO quoted as production skill (its reason is here, not there:
  `ledger_cvskill.md` K4); macro AUC defined again in passing.
- Results, *Skill against warming* (R5): opens with what it does differently (whole
  partitions there, each held-out cell by its offset here); "each bin is scored by only a
  few of the five forests, and the intervals resample forests" (JV's wording, 2026-12-14);
  the mapped bogs' current and future median offsets (+3.1 °C under SSP3-7.0).
- @fig-skill caption: ribbons are cluster-bootstrap intervals over the five training
  partitions; LOPO drawn as thin dashed lines for reference.
- @tbl-cv caption: per-class recall, the G-mean and the block split are in S3 Table.
- S5 Table: per-bin offset range, counts, train-test pairs, forests, intervals.
- S1 Text *Dissimilarity index*: the applicability threshold taken from the pairwise arm.
- **Not carried anywhere: S2 Table has no chunk** (only its title line; found in M7,
  `ledger_predictors.md`, "left for M9"). `ms/tables/tbl_partitions.csv` exists.

Carried notes: from M1 (`ledger_projmapping.md`), say the curves are recall, false-positive
rate and AUC per bin; from R5 (`ledger_skillwarming.md`, point 5), say why each bin is
scored by only some of the five forests; from R4/R7, "five equal groups of 373" cannot
hold for 1,864 cells.

**Checked against the outputs (2026-12-21):**
- `tbl_partitions.csv`: partitions 1-4 hold 373 raised-bog cells, partition 5 holds 372.
- `error_profiles_ci.csv`: **every** bin is scored by exactly four of the five forests
  (`n_models` = 4 in bins 1-8). The reason: a raised-bog cell is scored by the four forests
  not trained on its own partition, each placing it at a different offset; the
  warmest-partition forest scores only colder cells, so it never reaches the warm bin, and
  the coldest-partition forest never reaches bin 1.
- **The bins hold equal numbers of raised-bog *scores*, not cells:** 932 per bin = 1,864
  raised-bog cells x 4 forests / 8 bins. M10 says "equal numbers of raised-bog cells
  (932 each)"; the same wording is in the @fig-skill caption (R5, closed), and S5 Table's
  "Cells" and "Raised bogs" columns count scores too (S5's "Cells" sums to 380,256, about
  four times the frame).
- M9's opening number, "98% ... warmer than any **Norwegian** training bog"
  (`future_bog_share_above_no_bog_max`), uses a different reference from Results R2, which
  gives 90% beyond the warmest bog of the **pooled** training data
  (`future_bog_share_above_pooled_bog_max`). The cross-validation is on the pooled frame.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## M9 Partitions and cross-validation arms

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| P1 | A random cross-validation would test on cells with near-identical neighbours in training and say nothing about the projection (cited) | C5 | B | The *why* of the whole design; a reviewer asks it first | cross-validation | ok |
| P2 | "... which moves 98% of the Norwegian raised-bog cells into a climate warmer than any Norwegian training bog" | C5 | X the number; keep "which moves Norway's raised bogs into summers warmer than the training bogs" (Results R2 gives the number) | A Result stated in Methods, and against a different reference (Norwegian bogs only) from R2's (pooled, 90%) | | ok |
| P3 | "We therefore partitioned the training frame along bio10." | C5 | B, with bio10 written out ("warmest-quarter temperature (bio10)") | Abbreviation rule: spelled out where used in a section; *why* bio10 is in *Study system* (decision 4) | bio10 | ok |
| P4 | Raised-bog cells sorted on bio10, cut into "five equal groups of 373" | C5 | B, corrected: "five groups of equal size (372-373 cells)", or "five equal groups" with the counts in S2 Table | 1,864 / 5 is not whole (four of 373, one of 372) | | ok, short version |
| P5 | Other cells assigned to the partition whose bog range they fall in; cuts midway between adjacent bog groups; end partitions open-ended | C5 | B shortened ("the other cells by the same cuts"); the midway rule to the S2 Table note | *How*; the reader needs only that every cell falls in one partition | | ok |
| P6 | "... so that cells warmer than the warmest training bog are kept, in partition 5 (S2 Table)" | C5 | B | R4's decisive test (what the forest calls the cells beyond the warmest bog) depends on it | | ok |
| P7 | Two arms run on these partitions with the same learner | C5, C6 | B | | pairwise / leave-one-partition-out arms | ok |
| P8 | LOPO: trained on four, tested on the fifth (5 folds); resembles the production model; quoted as production skill | C5 | B | The reason R4 quotes it is given once, here | | ok |
| P9 | Pairwise: one forest per partition, tested on each of the other four (5 x 4 = 20 train-test pairs from 5 fits) | C6 | B shortened: "one forest per partition, each tested on the other four"; "20 train-test pairs from 5 fits" X (S5 Table's columns carry both) | The reader needs "five forests", which R5 and the figure use; the arithmetic is self-evident | | ok |
| P10 | "It trains on far fewer cells, so its skill is not the production model's" | C6 | B, here only; M10's repeat (W9) X | Said twice now | | ok |
| P11 | "... but it scores raised bogs far from the bogs the model learned from, and every bin of the offset axis below is scored by several of the five forests, which an interval over training partitions requires" | C6 | M to M10 (W8), where bins and intervals are defined; M9 keeps "it is used for the skill curves (next subsection)" | Forward reference to undefined bins and intervals (the 4a problem: terms before definitions) | | ok |
| P12 | "The pairwise arm is therefore the one the skill curves are fitted on." | C6 | Merged into P11's remaining clause | | | ok |
| P13 | Skill per fold: macro AUC (mean of the three one-vs-rest AUCs), and for raised bog its recall and false-positive rate (share of absence cells predicted raised bog) | C5 | B, with recall defined too ("share of raised-bog cells predicted raised bog"), and "predicted" = the most probable class | Recall is on the allowed list but defined nowhere in Methods; the @tbl-cv caption defines both | recall, AUC | ok |
| P14 | "Per-class recall, the G-mean and the split by data block are in S3 Table." | - | X (the @tbl-cv caption says the same) | Duplicate pointer; "G-mean" is not an allowed term | | ok |
| P15 | (missing) **S2 Table has no table** | C5 | S: add a chunk rendering `tbl_partitions.csv` (bio10 range, bog bio10 range, cells per class, Norway/Europe), with the midway-cut rule (P5) as its note | The body points to it twice (here and R4) | | ok |

## M10 Skill as a function of warming beyond the training bogs

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| W1 | "A single cross-validated score describes the model on average, but the projection is read at a specific place in climate space" | C6 | B | The *why* of the curves | | ok |
| W2 | "... about 3 °C warmer than the bogs the model learned from" | C6 | X (R5 reports +3.1 °C; the *why* stands without it) | A Result stated in Methods | | ok |
| W3 | Following pixel-wise accuracy estimation (Meyer; Ludwig), the pairwise held-out predictions used "as a calibration dataset" | C6 | B, citations kept, in plain words: the held-out predictions are the reference from which a projected cell's skill is looked up by its offset; "pixel-wise" and "calibration dataset" X | Not allowed terms; JV's own gloss for R5 was "a pixel-wise version of the cross-validation", which the plain wording keeps | | ok |
| W4 | Each held-out cell's signed bio10 offset from the median bio10 of the raised bogs in its forest's training partition | C6 | B | Defines the axis every Results section reads | offset from the training bogs | ok |
| W5 | Example: a cell at +2 °C was 2 °C warmer than the typical raised bog its model had seen | C6 | B | Earlier readers needed it | | ok |
| W6 | Signed, because warm-side and cold-side novelty are treated oppositely; an unsigned distance pools them | C6 | B | Departure from Meyer (`ledger_aoa.md` points here) | | ok |
| W7 | Eight bins with equal numbers of "raised-bog cells (932 each)", so the warm end does not rest on a handful of presences | C6 | B, corrected: equal numbers of raised-bog *scores*; each raised-bog cell is scored once by each of the four forests not trained on its partition; 932 to S5 Table | Wrong as written (see "Checked"); the correction also gives W8's reason for free | | ok |
| W8 | (missing, carried from R5) **why each bin is scored by four of the five forests** and why the pairwise arm, not LOPO, calibrates the curves (M9 P11, moved) | C6 | B, one or two sentences: each pairwise forest places the cells of four partitions at different offsets, so every bin is scored by four forests; under LOPO the bins and the folds are nearly the same cells, so most bins would be scored by one forest and carry no interval | The reason is in the code (`pl2_fitErrorProfiles.R`, "WHY LOPO CANNOT CARRY INTERVALS") and nowhere in the paper; R5's "only a few of the five forests" relies on it | | ok, but note that the intervals are not very convincing anyways, and we might drop them, so keep their description short |
| W9 | Skill per bin: "with the raised-bog one-vs-rest AUC added to the fold metrics" | C6 | B, rewritten to name the four per-bin metrics: raised-bog recall and false-positive rate, raised-bog AUC, macro AUC (carried from M1) | M1's reader did not know what "skill" on the curve was | recall, AUC | ok. Do we need to add a motivation/rationale for each? Maybe in an ealier section? |
| W10 | Intervals: resample the five training partitions, not cells or train-test pairs, because cells scored by one forest share it (cluster bootstrap, 500 resamples) | C6 | B shortened: "intervals resample the five forests, not cells, because cells scored by one forest are not independent"; "cluster bootstrap, 500 resamples" kept as a parenthesis; "or train-test pairs" X | R5 and the caption use "resample forests"; the pair detail is for the specialist and is in the code | | ok |
| W11 | "The curves describe models trained on a fraction of the production model's data, so they are not an estimate of the production model's skill." | C6 | X (said in M9, P10) | Said twice | | ok |
| W12 | "Nor are they a uniform lower bound on it: binned the same way, the leave-one-partition-out arm gives a curve of a different shape, not one shifted upwards." | C6 | B, joined to a pointer that the LOPO curve is drawn in @fig-skill for reference | A reviewer's first idea is to read the pairwise curve as a conservative bound; the figure shows the answer | leave-one-partition-out | X, this is preempting results more than necessary |

**Terms not on the allowed list:** *calibration dataset*, *pixel-wise* (W3: plain words),
*G-mean* (P14: cut), *cluster bootstrap* (W10: kept in parentheses after the plain-words
reason, as R5's caption uses it; propose to allow it, question 3). *argmax* is not used.

**Expected length:** M9 about 175-190 (P2, P9's arithmetic, P11, P14 out; P5 shortened;
P13 adds about 8), M10 about 200-220 (W2, W3's jargon, W11 out; W7/W8 add about 35, W9
about 10): **about 375-410** against 400, before the reading tests (expect +10-30%).

**Supplement moves:** P5's midway rule to the new S2 Table note (verbatim first). W7's
932 is already in S5 Table. Nothing else moves.

## Questions for JV

1. **P2 / W2, numbers in Methods.** Both openings cite a Result to motivate the method
   (98% beyond the Norwegian bogs; +3 °C). Proposed: drop both numbers and keep the
   motivation in words. Alternative: keep P2 but on the pooled reference (90%, as R2).

> JV: agreed, drop the numbers.

2. **W7, scores not cells.** The same slip is in the @fig-skill caption ("eight bins with
   equal numbers of raised-bog cells") and in S5 Table's "Cells" and "Raised bogs" columns
   (counts of held-out scores, about four per cell). Fix those too while here (the caption
   is in closed R5: one word, "cells" -> "scores"), or leave them for the Supplement pass?

> Fix now

3. **W10.** Add *cluster bootstrap* to the allowed terms (defined in place as "resampling
   the five forests, not cells")? It is already in the @fig-skill caption and S5 Table.

> Dont use it as a term, just explain it (each time).

4. **Why bio10 for the partitions.** *Study system* says it is "the axis the projection
   travels"; the pipeline's rule is the top *materially shifting* predictor (importance x
   projected shift, `CLAUDE.md`). Is decision 4's wording enough, or should M9 add one
   clause (e.g. "the predictor that combines high importance with the largest projected
   shift, S1 Table")? Proposed: leave it to *Study system* (M14, not yet done).

> Add the combination wording (potentially to *Study system* if it fits better there.)

## Cold-read questions for JV (optional)

1. Why are there two cross-validation arms, and which one's numbers describe the
   production model?
2. A projected cell sits at +2.5 °C. Which bin's numbers does it take, and why is the
   interval on them wide?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

## JV's decisions (2026-12-21)

All rows ok, except: P4 the short version ("five equal groups", counts in S2 Table); W8 ok,
but keep the intervals' description short (they may be dropped); W9 ok, and asked whether
each metric needs a reason (answered in M9: the AUC measures ranking whatever the cut-off,
recall and false-positive rate what the map does with its predicted class); W12 X
(pre-empts the Results). Q1: drop both numbers. Q2: fix the caption and S5 Table now. Q3:
no new term; explain "cluster bootstrap" in plain words each time. Q4: add the
importance-and-shift wording, in *Study system* if it fits better there.

**Departures when applying it:**
- **Q4: bio10 was not chosen by the importance x shift rule.** It is pinned in
  `R/config.R` (`PARTITION_AXIS`): the earlier data-driven rule (top-importance predictor
  among those shifting >= 0.5 SD) picked a collinear temperature predictor after the gsp
  rerun. Among the climate predictors, growing-season temperature (gst) ranks marginally
  above bio10 in importance (0.0121 against 0.0120 over all classes; 0.0341 against 0.0315
  for raised bog), and bio10 shifts 0.87 SD (gsp 1.03 is the largest). So *Study system*
  decision 4 now says "one of the two most important to the model, and it shifts by almost
  one standard deviation under SSP3-7.0 (S1 Table)", guarded in `_setup.R`. `CLAUDE.md`
  ("cut along the top materially shifting predictor") is out of date on this; not changed.
- W8: the LOPO comparison kept as a parenthesis ("by at most two"; guarded: LOPO bins have
  1-2 forests, pairwise bins exactly 4).
- "Cluster bootstrap" replaced in the @fig-skill caption and the S5 Table note too.
- S2 Table: chunk added; P5's midway rule moved verbatim to its note.

**Counts:** 558 -> 535 after the first rewrite (metric reasons and the forest count cost
more than the cuts saved), 482 after tightening (M9 242, M10 240). *Study system* +27
(475 -> 502) for Q4. Render (HTML, both files): clean.

## Outside reader (step 4)

**Round 1** (482 words; (a) sure, (b) guessing: unsure a projected cell's offset uses the
same reference, (c) sure of the reason, guessing what "oppositely" means). Fixed: "five
equal groups" (equal in what: now raised bogs); "resembles the production model" (now
"trained on nearly as many cells"); how a projected cell gets its offset (one sentence,
pointing to *Projection and reliability mapping*); "oppositely" (now "skill need not change
in the same way on the warm and the cold side"); "raised-bog scores" defined; "thus four of
the five forests" did not follow from the binning (now the reason, with the warmest-partition
forest as the example) and the stray LOPO parenthesis dropped; the intervals called coarse
(five units); "whatever the cut-off" (now "before any class is predicted"). 482 -> 542
(M9 253, M10 289).

**Open, not taken up:** whether LOPO's skill is skill under novelty or on training-like
conditions (its folds 1 and 5 are themselves extrapolations): the Results report it as
production skill and split it by position in S3 Table.

**Round 2** (542 words; (a) sure, (b) guessing: how a projected cell maps to a bin is only
pointed to, (c) sure). Fixed: "score" for one forest's prediction clashed with "skill score"
(and with the class *scores* of *Projection and reliability mapping*): now "held-out
predictions" in the body, the @fig-skill caption and the S5 Table note and columns (this
supersedes "scores" in Q2's fix); "every bin is scored by four" read as a design guarantee
(now "in practice"); **the intervals resample, within each bin, the forests that scored it
(four), not all five** (`pl2_fitErrorProfiles.R`, l. 363: clusters = the bin's training
partitions); round 1's text, the caption and the S5 note said "the five forests", now
corrected. 542 -> 545 (M9 253, M10 292).

**Open, for JV (not taken up):**
1. Why the curves are not built from LOPO (the reader guessed right: LOPO's held-out cells
   lie close to their training bogs, and its bins hold one or two forests). The parenthesis
   that said so was dropped after round 1 as a stray; one clause could return.
2. **Is an offset from one partition's bog median comparable with an offset from the
   pooled median?** A pairwise forest at +2 °C is beyond a narrow band it learned; the
   production model at +2 °C may still be inside its range. Reviewer-level, and the core
   assumption of the curve; the Discussion (ii) may be the place.

> JV: good question. I suppose this is something we ccould quantify, e.g. by measuring not only ofset from median, but also the distance from the nearest bog in the training partition. But I dont think I want to make this pipeline change now. Lets note it for future work and for the Discussion.

3. Whether LOPO's skill is pessimistic (its folds extrapolate to the held-out partition);
   R4 reports it as production skill.

> Maybe one could argue slightly pessimistic, but I probably wouldn't.

4. Cells colder than the coldest bog fall in partition 1 (S2 Table note says the end
   partitions are open-ended); a projected cell beyond the end bins takes the end bin's
   values (said in *Projection and reliability mapping*).

**Expected vs actual:** 375-410 expected; 545 after two reader rounds (guide 400). The
reasons for the metrics (W9), the forest count (W8), the projected cell's offset and the
interval caveat are what the readers needed.

## Cold-read questions for JV (optional), as above.

## Metrics made consistent (JV, 2026-12-21)

JV asked why Table 3 lacks raised-bog AUC while Fig 4 has four metrics. No reason: the fold
metrics (`pl2_evaluate.R`) save only the macro AUC. Decided (JV): raised-bog AUC, recall and
false-positive rate everywhere (Table 3, Fig 4, M9, M10, R4); macro AUC only in S3 and S5
Table; metrics named once, in M9; S5's "Train-test pairs" column dropped. Done in f0d724f
(raised-bog AUC per fold computed in `make_figures.R` from the saved CV predictions).
R4 gains: the warmest partition's raised bogs ranked close to chance (LOPO 0.52; pairwise
forests 0.42-0.58). JV: the slope explanation (non-peat flat in the warm European
partition, steep in the training partitions) possibly for the Discussion, not here.

**Open, blocking R5:** the bin AUC on the curves is pooled across forests and so inflated
at the ends (warm bin 0.69 pooled, 0.52 within forests); `notebook.md` 2026-12-21. The
explanation JV wanted next to the 0.52 ("the pairwise warm-bin AUC comes from forests
scoring cooler partitions") was mine and is wrong: two thirds of the warm bin is
partition 5, and the pooled value is above all of its parts. R5's AUC sentences untouched.

Counts: M9 246, M10 262 (508), R4 225.
