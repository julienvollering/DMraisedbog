# Decision table: "Partitions and cross-validation arms" (M9) and "Skill along the temperature gradient" (M10)

Status (2026-12-28): **decided by JV and applied**, 573 -> 339 words (M9 195, M10 144). The AUC, recall and
false-positive rate are defined in the @tbl-cv caption only (G11). One outside read, below. Replaces `ledger_cvarms.md`, which was decided on the
pairwise-arm text that the skill revision has since rewritten; JV's answers there are kept where they
still apply. Before: M9 300 + M10 273 = **573** words; guides 200 + 200 = 400.

Placement: **B** body, **S** Supplement, **X** cut (said elsewhere, or self-evident). Both
subsections serve **C5** (the loss is not explained by a model that defaults to absence outside its
training range) and **C6** (at the mapped bogs the false-positive rate can be read off the
gradient, the recall cannot).

**One statement is wrong as written** (G6): the leave-one-partition-out forests are not all "trained on
nearly as many cells as the production model". Partition 1 holds 72% of the cells, so the forest
that leaves it out trains on 28% of them (26,627 of 95,064); the other four train on 82-98%.
All five do keep 80% of the raised-bog cells, and the raised bogs, the rarest class, set the
size of the balanced sample each tree is grown on. Results, *Cross-validated skill* (closed) repeats the
statement.

What the rest of the paper already carries:
- *Study system*, decisions 4 and 5: why bio10, and that skill is read on it.
- Results, *Skill along the temperature gradient*: which arm matches which scenario, with the reason;
  recall cannot be tested above 18.05 °C.
- @fig-skill caption: bin width, which forests cover which range, thin bins, and the 18.05 °C limit.
- @tbl-cv caption: recall and false-positive rate defined.
- S5 Table note: the minimum numbers of cells per bin. S3 Fig: the three axes compared.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## M9 Partitions and cross-validation arms

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| G1 | A random cross-validation would test on near-identical neighbours and say nothing about a warmer climate (cited) | C5 | B | The *why* of the design | ok |
| G2 | Partitioned along bio10: raised bogs sorted and cut into five equal groups, other cells by the same cuts | C5 | B | The design itself | ok |
| G3 | Cells warmer than the warmest training bog fall in partition 5 | C5 | B | The key test in Results depends on it | ok |
| G4 | Two arms, same learner | C5, C6 | B, merged into G5 | | ok |
| G5 | Leave-one-partition-out: train on four, test on the fifth | C5 | B | | ok |
| G6 | "trained on nearly as many cells as the production model, its skill is quoted as the estimate of production skill" | C5 | B, corrected: each forest keeps four fifths of the raised bogs. Same correction in Results | Wrong for one of the five folds (above) | ok |
| G7 | Interior folds test inside the temperature range, end folds make the forest extrapolate | C5 | B, shortened | Needed to read the figure and the averages in @tbl-cv | ok |
| G8 | Interior folds are the most relevant to SSP1-2.6, and why | C6 | B as a clause; the reason X | Results gives the reason next to the numbers | ok |
| G9 | Warm truncation is the most relevant to SSP3-7.0, and why | C5, C6 | B as a clause; the reason X | As G8 | ok |
| G10 | Warm truncation: five forests, each trained below a cutoff (15.95-17.00 °C) and tested on every warmer cell | C5 | B | The design itself | ok |
| G11 | AUC, recall and false-positive rate defined, for raised bog against the other two classes | C5 | B, shortened | Defined once in Methods; the caption repeats two of them | X, maybe redefine all three in caption? |

## M10 Skill along the temperature gradient

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| H1 | One score averages over all temperatures, but the projection is read at the mapped bogs' temperatures (three sentences) | C6 | B, one sentence | The *why*, now said three ways | ok |
| H2 | Held-out cells binned by bio10 (0.25 °C); recall and false-positive rate per bin | C6 | B | | ok |
| H3 | Three interior forests cover about 15-16 °C, the five warm-truncation forests the temperatures above | C6 | B, shortened | The reader needs to know that the curve joins two arms | ok |
| H4 | Skill computed within each forest, then averaged over forests | C5, C6 | B | The point of the skill revision | ok |
| H5 | Minimum numbers of cells for a forest to enter a bin, and for a bin to count as thin | C6 | S (already in the S5 Table note); body: "bins with few raised bogs are marked as thin (S5 Table)" | *How* | ok |
| H6 | Recall cannot be tested above 18.05 °C | C6 | X here | A finding; Results says it twice and the caption once | ok |
| H7 | Methods exist that give each cell a skill by its similarity to the training data (cited) | C6 | B, merged with H8 | A reviewer will ask why these were not used | ok |
| H8 | bio10 was used instead, because false-positive rates followed it more closely than the offset or the dissimilarity index | C6 | B, one clause; the two distance measures described in S3 Fig only | The reason stays, the detail is in the figure's caption | ok |

**Expected length:** M9 about 205, M10 about 145, together **about 350** before the reading tests, which
usually add 10-30% (385-455). Nothing new goes to the Supplement.

## Question for JV

1. **G6, wording.** Proposed: "each forest keeps four fifths of the raised-bog cells, so its skill is
   quoted as the estimate of production skill". Is that enough of a reason, or should the text also
   say that the fold without the coldest partition trains on far fewer absence cells?

> JV: Enough of a reason.

## Cold-read questions for JV (optional)

1. Which cross-validation arm speaks to which scenario?
2. Why is skill shown along bio10 and not as one number?

## Outside reader (step 4)

**Round 1** (2026-12-28; (a) sure, (b) fairly sure). Understood: which arm goes with which scenario, and why
skill is shown along bio10. Fixed: "extends the gradient at its warm end" read as the opposite of removing warm data;
the "so" behind production skill (now also: together the forests test every cell once, which is what the warm-truncation
arm does not do; added to JV's G6 wording) and which mean is meant; one fold = one forest; "warmer than the training
bogs" holds under SSP3-7.0 only; "used bio10 instead" for what.

**Open, for JV:**
- O1 (a), against G11: the metrics are defined too late. M10 uses recall and the false-positive rate, and Results
  opens with the AUC, before the @tbl-cv caption.

> JV: Okay, a short sentence in Methods for all three

- O2 (b), Results *Cross-validated skill* (closed): 68% against 22% false positives above the warmest bog is
  unexplained. Checked: the forest without the warmest partition and the truncation forest cut at 15.95 °C have nearly
  the same training data and call 68% and 59%; the other four truncation forests call 9-19%. The mean (22%) describes none
  of them, and "does not simply default to absence" rests mostly on the two forests trained on the coldest range.

> JV: Report a range for the truncation arm (9-59%?), and soften the sentence about defaulting to absence.

Applied. **Correction to O2:** C5 does not rest on two forests. In the bins around 18 °C (17.75-18.25 °C) all five
truncation forests call 57-78% of the absence cells raised bog (@fig-skill); they part further up, where only the one cut at
15.95 °C keeps calling raised bog.

- O3 (a), partly fixed: the interior folds are "closest to SSP1-2.6", but 76% of the mapped bogs end up warmer than
  they cover. Results says so; Methods gives only the range (15 to 16 °C).

> JV: Leave as is

- O4 (b): why the two end-partition forests are not in the bins is not said (the warmest one nearly repeats a
  truncation forest).

> JV: Leave as is

**Not taken up:** no number for "thin" (Fig 4 caption and S5 Table have it); macro AUC and G-mean in the caption;
the paragraph on similarity could go to the Supplement (H7 and H8 keep it).

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.
