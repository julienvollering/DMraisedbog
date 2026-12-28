# Decision table: "The model" (M12) and "Which raised bogs persist under the milder scenario" (M11)

Status (2026-12-28): **applied as drafted (every row ok; no edits by JV in the file when applied).** Before: M12 207 + M11 138 =
**345** words; guides 150 + 80 = 230. No outside read yet; JV reads and edits first.

Placement: **B** body, **S** Supplement, **X** cut (said elsewhere, or self-evident). M12 serves **C1**
(the model takes nearly all the bogs out of the raised-bog class) and every section that uses the
predicted class or the scores. M11 serves the second half of **C7** (the bogs that keep the class are the
coolest ones).

**One word is wrong as written** (N5): the forests that compare persisting with lost polygons are called
"balanced", here and in the S9 Table note. They use class weights but not the balanced sample size of the
production model. Checked on the same 108 and 405 polygons, one predictor: about 108 persisting and 216 lost per tree
(1 to 2), against 103 and 113 with the production model's settings. The separation is read as an AUC, which only ranks the
polygons, so I propose correcting the wording and not rerunning.

What the rest of the paper already carries:
- *Three classes*: the classes, and what an absence is.
- *Projection* (closed): the predicted class is the most probable of the three scores.
- *Software* and S1 Text *Random forest settings*: package, version and default values. **The 1,000 trees and the
  drawing without replacement are not in S1 Text**; they move there.
- S9 Table: the predictor sets (seven; the body lists five of them), the block sizes and how the blocks are made.
- Results, *A milder scenario*: uses only gdd10 (alone, and with 200 km blocks held out).

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## M12 The model

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| L1 | One random forest (the production model) fitted to the pooled three-class frame | C1 | B | Names the model the rest refers to | ok |
| L2 | The randomForestSRC package | - | X here | In *Software* and S1 Text | ok |
| L3 | Each tree grown on a class-balanced subsample, so that the 2% of cells that are raised bogs count as much as either abundant class (cited) | C1 | B | The one design choice a reader must know: it explains the scores and the over-call | ok |
| L4 | 1,000 trees; subsample drawn without replacement, three times the number of raised-bog cells, inverse-frequency probabilities | - | S (S1 Text *Random forest settings*) | *How* | ok |
| L5 | Predicted class = the most probable of the three | C1 | B, without "argmax" | Used throughout; "argmax" is not an allowed term | ok |
| L6 | "... which for a balanced forest needs no separately tuned threshold" | C1 | B, as a clause | SDM readers expect a threshold | ok |
| L7 | Default settings for variables per split and node size (cited); values in S1 Text | - | B, one clause: "with default settings (S1 Text)", citations kept | A reviewer asks about tuning | ok |
| L8 | The data block was never a predictor, and why ("Europe" as a shortcut for "warm") | C1 | B, shortened | A reviewer will ask; the reason is not obvious | ok |
| L9 | The raised-bog probability is not a probability at landscape prevalence; it is a score that ranks cells and decides the class (two sentences) | C1 | B, one sentence, without "rebalanced prior" | Needed to read the maps and the two loss criteria | ok |

## M11 Which raised bogs persist under the milder scenario

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| N1 | Question: do the polygons still raised bog under SSP1-2.6 differ from those that become non-peat? | C7 | B, with both numbers of polygons (108, 405) | The *why*, and the sample size | ok |
| N2 | The few polygons that become other peat (30) left out; each polygon represented by its predictor means | C7 | S (S9 Table note) | *How* | ok |
| N3 | AUC of each predictor alone | C7 | B | Results quotes it for gdd10 | ok |
| N4 | Cross-validated AUC of a forest on one predictor set at a time, five sets listed | C7 | B for the forest; the list X, "sets of predictors (S9 Table)" | Results uses only gdd10; S9 Table lists all seven | ok |
| N5 | "balanced random forest (500 trees)" | - | B as "a random forest"; class weights and 500 trees to the S9 Table note, where "balanced" is corrected too | Wrong as written (above) | ok |
| N6 | Neighbouring polygons mostly share their fate, so a forest can recognise places; spatial blocks held out | C7 | B, shortened | Results claims "their climate, not their location" and rests on this | ok |
| N7 | Complete-linkage clusters of centroids, cut at 20, 50, 100, 200 km; separation read from the largest | C7 | B only "blocks of polygons up to 200 km across, and read the separation from the largest"; the rest X | The S9 Table note has the clustering | ok |

**Expected length:** M12 about 120, M11 about 80, together **about 200** before the reading tests (which usually add
10-30%).

## Question for JV

1. **N5.** Correct the wording only (proposed), or also rerun `R/pl2_persistenceSeparation.R` with the production
   model's balanced sample size, so that "balanced" becomes true? A rerun would change the values in S9 Table slightly.

## Cold-read questions for JV (optional)

1. Why does a forest trained this way need no threshold?
2. Why were whole blocks of polygons held out?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.
