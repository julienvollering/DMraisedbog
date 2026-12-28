# Decision table: "Study system, question and design" (M14), with the schematic figure

Status (2026-12-28): **decided by JV and applied**, 504 -> 219 words; the figure is Figure 1. Label differences between the blocks stay out of
panel A (one neutral clause in the caption). No outside read yet. Before: **504** words; guide 250. Methods + Results are 5,412 against 5,300,
so the budget is met if this section ends at about 390 words or fewer.

Figure sketch: `ms/figures/fig_design.png`, section `## fig-design` in `ms/make_figures.R`. In `ms.qmd` as `@fig-design`.

Placement: **B** body, **F** carried by the figure, **I** to the Introduction (moved verbatim into its notes),
**X** cut (said elsewhere, or self-evident).

## What the figure carries

- **A**: the data, the three lines of evidence with the question each one asks, and the future climate they share.
- **B**: one temperature axis (bio10) for the training data, the mapped raised bogs (today and both scenarios) and
  what each cross-validation forest is trained and tested on. It shows, without text: why European data are needed
  (decision 1), why bio10 is the test axis (decision 4), that SSP3-7.0 takes most bogs past every training raised bog
  while SSP1-2.6 does not, and which cross-validation arm covers which scenario.
- All values are read from the pipeline outputs. B's scenario bars repeat the shaded bands of @fig-skill.

**One sentence holds for one scenario only** (T4): "The future climate of Norway's raised bogs lies outside the range they
occupy today." Share of the mapped raised bogs that become warmer (bio10) than the warmest of them today (16.4 °C): 99% under
SSP3-7.0, 47% under SSP1-2.6.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| T1 | What a typical raised bog is (domed, fed by precipitation only) | - | I | Belongs with the first mention of raised bogs | ok |
| T2 | The band of climate raised bogs occupy, and what replaces them on the cold and warm sides (cited) | C2 | I | *Three classes* says in Methods that raised bogs are climatically intermediate | ok |
| T3 | Norway holds the north-western edge, so its raised bogs sit at the cool end | C1 | B, one sentence | The reason the question can be asked at all | ok |
| T4 | The question; and that a Norwegian-only model would have to extrapolate | C1 | B, with "under SSP3-7.0" added | The question itself; corrected (above) | ok |
| T5 | Decision 1: pool European and Norwegian data; Europe covers the whole projected range | C1 | B, merged with T4; F | Follows directly from T4 | ok |
| T6 | Decision 2: three classes, and why | C2 | X | *Three classes* gives the reason in full | ok |
| T7 | Decision 3: both blocks built the same way | - | X | *Three classes* and *Land-use screen* say it | ok |
| T8 | Decision 4: bio10 is the axis for partitions, skill and the absence draw; one of the two most important climate predictors, and it shifts by almost one standard deviation | C5, C6 | B, two sentences; defines bio10; F | Used by every later section; the reason JV asked for (`ledger_cvarms.md`, question 4) | ok |
| T9 | Decision 5: reliability read on bio10; dissimilarity index only as a mask | C6 | X | *Skill along the temperature gradient* and *Area of applicability* say it | ok |
| T10 | Three lines of evidence, one sentence on what each asks | C1, C3, C4 | B, one or two sentences pointing to A; F | The structure of the paper; the questions are in the figure | ok |
| T11 | "... that fail in different ways": two compare places and mix formation with persistence, the third compares times | C3, C4 | B, one short sentence (two compare places, the third times); the formation/persistence part X | Discussion (iii) has it, and the opening of *The climate history* the space-for-time part | ok |
| T12 | They share the projected future climate and differ in what they take as precedent | C3, C4 | X; F | Discussion (i) has it; A shows the shared climate | ok |
| T13 | Roadmap: the order of the sections | - | X | The figure and the headings do this | ok |

**Expected length:** about 170 before the reading tests, 190-220 after. Methods + Results would then be about **5,100-5,130**,
some 170-200 under the budget. The Introduction gains about 60 words (T1, T2) in its own budget of 900.

## Questions for JV

1. **Figure number.** As the first figure cited it becomes Figure 1 and all the others move up by one. The five
   main-text figure numbers typed by hand in `supplement.qmd` move with it. Agreed?

> JV: Agreed. 

2. **B's scenario bars.** They show the projected warming in Methods, before Results. It is an input to the model, not a finding, and the
   panel makes its point only with them. Keep?

> Keep.

3. **Anything missing from A?** The occupancy analysis uses SSP3-7.0 only; the caption can say so.

> JV: Unsure whether we should mention the label differences between blocks in the top left box of A. It could highlight the quality of the Norway data, but draw into question the pooling. Separately, I dont love the "tested as in B" wording for the RF box; perhaps just "tested with cross-validation" or "tested by partitioning".

## Cold-read questions for JV (optional), on the figure alone

1. Why was a model trained on Norwegian data alone not enough?
2. Which scenario can the cross-validation test properly, and which not?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.
