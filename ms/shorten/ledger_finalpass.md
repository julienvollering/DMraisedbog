# Decision table: whole-manuscript pass (outside reader on the full Methods and Results)

Status (2026-12-28): **decided by JV and applied** (A4: no change). Methods + Results 5,154 -> 5,138 words against 5,300 (162 left).
A2 was applied as proposed; JV's question there is answered below the tables, and JV then had the argument (A1, C5) rewritten around that answer:
the projected loss rests on the warm absences in training. (A first version added "rather than a default"; dropped, because above 18.25 °C
the truncation RFs mostly predict absence too.)
An outside reader read the rendered Methods, Results, figures and Supplement cold. Claude checked every point below against the text
and the pipeline outputs. Line numbers are lines of `ms/ms.qmd` at the commit that adds this file.

**JV:** every cell starts as `ok` (= make the proposed change); overwrite only the rows you disagree with.

## A. The text claims more than the evidence shows

| # | Where | Problem | Proposed change | JV |
|---|---|---|---|---|
| A1 | *Skill along the gradient*, last sentence (l. 437); same claim in Discussion (ii) and claim C5 | "Not explained by an RF that turns to absence as soon as it leaves its training range". Just beyond their training range the RFs do turn to absence: recall 7% at 16.50-16.75 °C, false-positive rate 4% at 16.75-17.00 °C. They call raised bog liberally only further out (17.50-18.25 °C) | Narrow the claim: the RFs do not turn to absence *everywhere* beyond their training range. Same change in Discussion (ii) and C5 | ok |
| A2 | *Reliability*, last sentence (l. 500) | "The false-positive rate can be read off Figure 5 at each bog's temperature". The RFs shown there above 16 °C had seen no absences beyond their cutoff; the production RF was trained on 4,918 absences above 18 °C, so its rate there can differ. The error that matters for a projected loss is a missed bog, which cannot be tested | Drop the false-positive half; say that recall, which decides whether a projected loss is real, cannot be tested there | I'm not totally sure I understand the reasoning about the FPR; is it that truncation is likely pessimistic compared to production (bc production had more info) or just that the the truncation RF is uninformative of FPR in that range? |
| A3 | *Reliability* (l. 499) | "Well supported by labelled cells of the two other classes". 15% of the bogs' cells move into > 18 °C with 500-650 mm, where Europe has 111 training cells, all non-peat | "Supported", without "well" | ok |
| A4 | *Study system* (l. 102) | The pooled data "together cover all the summer temperatures projected for these bogs" reads as if extrapolation were solved; *Reliability* says it is not for raised bogs | Add that above 18 °C it is almost only the other classes that cover them | Dont need this caveat in that section. It is highlighted later. |
| A5 | *The future against the bogs' own past* (l. 373) | "The future lies beyond both records": the coolest end of the SSP3-7.0 bar in Figure 4 overlaps the warmest past | "Almost entirely" | ok |

## B. Many readers would stumble

| # | Where | Problem | Proposed change | JV |
|---|---|---|---|---|
| B1 | *A milder scenario* (l. 482-483) against *Which raised bogs persist* (l. 281) | "Interleaved with those lost ... climate, not their location" reads as the opposite of "neighbouring polygons mostly share their fate" (85% do). The climate claim itself holds: with 200 km blocks held out, gdd10 alone keeps 0.89 and the static predictors fall to 0.77 | Replace "interleaved" by saying that both groups occur in the same districts; keep the climate claim | Maybe "regions" or "counties" rather than districts? |
| B2 | *Occupancy* (l. 358-359), Figure 3 C legend, S4 Table column | "Future raised-bog cells" sounds like cells that will be raised bog; they are today's raised-bog cells in the future climate | "Today's raised-bog cells" in all four places | ok |
| B3 | *Occupancy* against *Skill along the gradient* (l. 431) | The bogs' median bio10 is 15.5 -> 19.0 °C in one section and 15.2 -> 18.7 °C in the other: the first counts cells, the second polygons, and nothing says so | Say "polygons" where they come in | ok |
| B4 | *Partitions* (Methods) against l. 433 | The interior RFs are "the case closest to SSP1-2.6", but 76% of the bogs end up warmer than they test | Add "up to 16 °C" in Methods | ok |
| B5 | *Three classes* | Non-peat is presented as the warm flank, but Figure 3 A shows most non-peat at the cold end | One clause: non-peat also covers cold mountains, and warming leads away from those | ok |
| B6 | *Study system* (l. 108) | "The absence draw is stratified on it ... skill is read on it": jargon before anything is explained | Plain words, same length | ok |
| B7 | *Cross-validated skill* (l. 395-396) | The values for the interior folds and for the RF without the warmest partition are in no table | Two rows in S3 Table | ok |
| B8 | Throughout | "Fold" is never introduced; Methods speaks of partitions and RFs | Introduce it once in *Partitions* | ok |
| B9 | Warmest training raised bog | 18.0 °C in two places, 18.05 °C in a third, while "> 18 °C" is also a class limit with one bog above it | 18.05 °C everywhere | ok |
| B10 | Figure 6 title, Table 4 | "Class probabilities" and "most probable", while Methods calls them scores and says they are not chances | "Class scores" in the Figure 6 title; Table 4 checked for the same | ok |
| B11 | HTM in the main text; "typical raised bog" at first use | Neither is dated or explained where a reader first meets it | Add the period to HTM. "Typical raised bog" is left for the Introduction | Spell out long form Holocene thermal maximum everywhere |
| B12 | European elevation | 30-90 m in *Predictors* (JV's wording, the source data), 66-108 m in S1 Text (the tiles we fetched) | S1 Text says that its figure is the tile resolution of the same data | ok |

## C. Cuts that pay for A and B

| # | Where | Said already in | JV |
|---|---|---|---|
| C1 | *A milder scenario* (l. 479): no mapped bog passes the warmest training bog under SSP1-2.6 | *Skill along the gradient* (l. 432); keep one short clause with the contrast to SSP3-7.0 | ok |
| C2 | *Projected change* (l. 454): "compared in the next subsection"; *Occupancy* (l. 354): "compared with it in a later subsection" | Signposts only | ok |

Expected: the additions cost 50-70 words and the cuts save about 50, so Methods + Results stay near 5,170, under budget.

## A2: is truncation pessimistic, or uninformative, about the production RF's false positives?

Both: Figure 5 shows other RFs than the one that makes the projection, and near 18 °C they are far too pessimistic about it.
The production RF was checked on its own training cells with only the trees that had not used the cell (read from the saved model, nothing refitted):

| bio10 (°C) | Absences | Called raised bog, truncation RFs | Called raised bog, production RF |
|---|---|---|---|
| 16.50-16.75 | 1,389 | 9% | 9% |
| 17.50-17.75 | 302 | 36% | 2% |
| 17.75-18.00 | 279 | 62% | 0% |
| 18.00-18.25 | 809 | 70% | 0.1% |
| above 18.25 | 4,109 | 10-29% (bin means) | 0% |

The production figures are optimistic, because neighbouring cells are in training. But the low rate is no reassurance about a projected *loss*: an RF
that calls almost nothing raised bog above 17.75 °C makes few false positives and would also miss raised bogs there. Only recall could show that, and there
is one raised bog to test it on. **Consequence for claim C5:** the liberal calls near 18 °C are a property of the truncation RFs, not of the production RF.
On the same check the production RF recovers 93-98% of the raised bogs at 16.00-16.75 °C (truncation RFs: 7-35%), again optimistic.

## Question for JV

**The harder test of SSP1-2.6.** 67% of the mapped bogs end up at 16-17 °C under SSP1-2.6. The only RFs tested there found 7-35% of the raised bogs.
Some of the projected loss under SSP1-2.6 could therefore be bogs the RF misses rather than bogs that are lost. Results gives both facts;
the Discussion notes only say that this range was tested by extrapolating RFs. Should Discussion (ii) say it outright? Recommended: yes, a reviewer will ask.

> JV: As recommended, be explicit in the Discussion.

## Already fixed (clear errors)

- Figure 2 (A) was cited for a warm area it does not show; it is now cited for the region.
- The last sentence of *Projected change* was not grammatical.
- The strict criterion is reached by nine in ten mapped raised-bog *cells*, not bogs.
- "9% of them" could be read as 9% of the RFs.
- The AUC of 0.94 for gdd10 on its own was in no table; it is now in the note to S9 Table.
- `mgcv` was missing from the software table (reference: TODO(JV)).
- Supplement: file paths removed from two captions; the S figures no longer also say "Figure 1-3"; G-mean explained in S3 Table.

## Raised by the reader, no change proposed

- European raised bogs go slightly colder than Norwegian ones (11.7 against 12.1 °C): "cool end" is about the region, not the coldest single bog.
- Why gdd10 and not bio10 in *A milder scenario*: present-day gdd10 separates the two groups about as well as any single predictor (0.94; gdd5 0.95, bio10 0.94), and *Study system* says they are nearly interchangeable.
- Reviewer questions for the Discussion: the large sites left out above 18 °C, and a second climate model.
