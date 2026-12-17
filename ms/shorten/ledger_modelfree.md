# Decision table: "Model-free description of the projection problem" (M3)

Status (2026-12-17): **closed.** 406 -> 257 after the cut, 278 after two outside-reader
rounds, 276 after JV's edits (5756ca8, 545a750). Budget 200 (a guide only; Methods is 4,440
against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. The section exists for **C3** (and for the
first half of C1: where the future climate lies). Section 4 decision: it stays separate
from the climate history (M2).

What the rest of the paper already carries, so this section need not:
- Results "Where the future takes today's raised bogs" (closed) gives the future bio10
  numbers, the growing-season precipitation shift in standard deviations, why the grid is
  read in Europe alone (Norway does not reach 18 °C), and the caveats on the warm cells
  (presence rule, small warm area).
- "Labels, land-use screen and absence draw" (pilot, closed) ends by saying the draw
  distorts prevalence on purpose and that "the model-free analysis below uses weights to
  undo" it. The pilot calibration notes say this section can now just refer back.
- S4 Table's note gives the weight formula (candidates over drawn, by block, class and
  1 °C stratum) and the difference between design-weighted and sampled prevalence.
- Fig 2 shows the band edges (dotted lines, panels B and C).

What this section must still do: name the **occupancy grid** (M2 opens with "The occupancy
grid compares ..." and this section never uses the phrase), and define **design-weighted
prevalence** in plain words (allowed term, after definition).

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Paragraph 1: the two questions

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| F1 | "Before fitting any model we asked two questions of the data alone." | C1, C3 | B | The *what* of the section in one line | | ok |
| F2 | Q1: where does the future climate of today's Norwegian raised bogs lie relative to the climates the training data sample? | C1 | B, merged with F7 (the question and its method in one sentence) | Question and method say the same thing twice | | ok |
| F3 | Q2: among the training cells that already have such a climate, how common are raised bogs? | C3 | B | The question C3 answers | | ok |
| F4 | Q2 is an observational reading of the same evidence the model is asked to generalise; it does not depend on a learner, though it depends on how the absences were drawn, which it corrects for | C3 | B the first half (why a model-free line: it reads the same evidence without a learner); X "which it corrects for" (F9-F10 say it) | The *why* of the line; the correction is said once, where it is described | | ok |
| F5 | The description is exploratory and built on SSP3-7.0 alone | C3 | B, one clause | A reviewer asks which scenario | | ok |
| F6 | "The milder scenario (SSP1-2.6) enters only where it is named, in the comparison of projected change at the mapped raised bogs." | - | X | Self-evident once F5 names SSP3-7.0; also out of date (the milder scenario now has its own Results subsection) | | ok |

## Paragraph 2: the occupancy grid and its weights

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| F7 | We carried the n Norwegian raised-bog cells to their 2071-2100 climate and compared their bio10 with the training data | C1 | B (with F2) | The method of Q1; Results gives the numbers | bio10 (allowed) | ok |
| F8 | Training cells cross-tabulated on bio10 (< 14, 14-16, 16-18, > 18 °C) and growing-season precipitation (< 500, 500-650, > 650 mm); per block, prevalence of raised bog in each grid cell, next to the share of future raised-bog cells landing there | C3 | B, and **named the occupancy grid here**; band edges kept (cheap, and Results reads "> 18" and "> 650" by them) | The method of Q2; M2 refers to "the occupancy grid" by name | gsp: drop the abbreviation, write "growing-season precipitation" (Results does) | ok |
| F9 | The training frame does not give that prevalence directly, because the draw takes the same number of cells from every 1 °C stratum of bio10, sampling the strata at rates that differ by orders of magnitude | C3 | B, one clause referring back to the absence draw ("which the absence draw distorts on purpose, above"); X the restated mechanism | The pilot section already explains it and promises this correction | stratum (defined in Labels) | ok |
| F10 | Each absence weighted by candidates of its class in its block and stratum over the number drawn there (raised-bog cells weight 1); prevalence = raised-bog cells over weighted number of all cells | C3 | B in plain words, as the definition of *design-weighted prevalence*: each absence counts for the candidate cells it was drawn from, so the absences are weighted back to their frequency in the landscape (the wording of the Fig 2 caption); X the formula (S4 Table's note has it) | The reader needs what a weight stands for, not the ratio | design-weighted prevalence (allowed, defined here) | ok |
| F11 | "The reading is model-free, but design-corrected." | C3 | X | Repeats F4 and F10 | | ok |
| F12 | The weights correct the stratification on bio10 only | C3 | X | Within a stratum the draw is random, so nothing else needs correcting by weights; what the weights do *not* undo (which presences qualified) is said in Results with its size | | ok |
| F13 | The blocks are not compared with each other: Norway's raised bogs are a complete inventory and Europe's a selection of qualifying protected-area records, so a contrast across temperature bands is read within one block | C3 | B, one sentence | A reviewer asks why Fig 2B shows Europe only and S4 Table both blocks side by side; Results gives the other reason (Norway does not reach 18 °C) | | ok |

## Paragraph 3: why two axes

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| F14 | "Temperature is the axis the projection travels." | C3 | B, merged with F15 into one sentence | Half of the why of the grid | | ok |
| F15 | Growing-season precipitation is the moisture axis: raised bogs are ombrotrophic, so a warm-and-dry analogue would say little about a warm-and-wet future, and the grid keeps the two apart | C3 | B | This is what makes C3 an answer to "precipitation decides" (`claims.md`, C3 context); the drop is read within the wet column | ombrotrophic (defined in Study system) | ok |
| F16 | Under the scenario the mean growing-season precipitation over the Norwegian training cells shifts by x standard deviations, so the grid reads prevalence at the moisture the future brings | C3 | X | Results gives the shift; that the grid reads the future's moisture follows from F8 (the share of future cells per band) | | ok |

**Terms not on the allowed list:** *gsp* (dropped; written out, as in Results);
*occupancy grid* (named and described here, as M2 needs); *stratum* (defined in Labels).
No term is added to the list.

**Expected length:** about 170-200 words after the cut (F6, F11, F12, F16 out; F9 and F10
to a back-reference and a plain definition; F2 merged with F7, F14 with F15). The reading
tests usually add 30-50%, so about 230-280 at close.

**Supplement moves:** none. F10's formula is already in S4 Table's note; F9's mechanism is
in "Labels, land-use screen and absence draw"; F16's number is in Results.

**Possible rename (JV's call, not proposed as a row):** "Model-free description of the
projection problem" describes the section's role, not its content; something like "Where
the future climate is observed today" would match the Results heading it serves. Other
sections refer to it as "the model-free analysis below" and "the occupancy grid", not by
title.

> JV: How about "A model-free description of climate occupancy"?

## Cold-read questions for JV (optional)

1. Why are the absences weighted before prevalence is read, and what does one weight stand for?
2. Why is the contrast across temperature bands read within one block, never between Norway
   and Europe?
3. Why does the grid keep precipitation as a separate axis instead of reading temperature alone?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

**Departures when applying it:**
- Title: JV's "A model-free description of climate occupancy" (also in `budget.csv`).
- F7: the 1,116 cells stay in Q1 itself ("the 2071--2100 bio10 of the ... cells"), so Q1
  needs no separate method sentence.
- F10: "(S4 Table)" points to the formula; Fig 2 B and C are cited for the grid.
- Length: 257 after the cut, not 170-200; the back-reference and the plain definition of the
  weight are longer than the formula they replace.

## Outside reader (step 4)

**Round 1** (257 words; (a) sure, (b) and (c) fairly sure). Fixed: "each cell of this
occupancy grid" read as a 250 m cell (now "each combination of bands"); one grid or one
per block (now "of each block separately"); Q1's reference was vague (now "the bio10 of the
pooled training cells"); which panel shows what (B prevalence, C future share); the
denominator (now "all three classes") and the presence weight ("raised-bog cells counted
once"). 257 -> 274.

**Open, not taken up** (reviewer-level, or in Results/S4 Table): counts per band and no
intervals (S4 Table has the counts); why these band edges; whether the European presence
selection varies with temperature (Results states the presence-rule caveat and its size);
the shortfall redistribution and the weights; one climate model (TODO in Predictors);
growing-season precipitation rather than a water balance (S2 *Limits* says it for the
climate history; not said here); "the axis the projection travels" read as a metaphor;
what the answer feeds (Study system's three lines of evidence).

**Round 2** (274 words; (a) sure, (b) and (c) fairly sure). Fixed: Q2's "already have such
a climate" did not say when (now "today"); "counted once" read as "not double-counted" (now
"given weight 1"); Q1 had no panel (now Fig 2A). 274 -> 278.

**Proposed to JV, not applied:**
- "Temperature is the axis the projection travels" was read two ways in round 2 (climate
  change mainly moves bio10, or the model is projected along bio10) and as a metaphor in
  round 1. It is JV's sentence from the old text.
- The between-block reason clicked only once the reader worked out that Europe's absolute
  prevalence is depressed by the selection of presences; a half-clause could say so.

**Open, not taken up** (reviewer-level): band edges and sensitivity; counts and intervals
(S4 Table has counts); whether the European presence selection varies with temperature;
how Europe's trend carries over to Norway (that is the argument of C3, for the Discussion);
how the screen affects the candidate pool; what makes a cell a raised-bog cell (Norway
section); one climate model; whether Fig 2C uses future precipitation (its caption says
2071--2100 climate).

## JV's edits (5756ca8, 545a750)

278 -> 276. "reads the evidence the model learns from without a model, so its answer" became
"reads the same evidence the model learns from, but its answer". The two points proposed to JV after round 2 (the
"axis the projection travels" sentence; why Europe's level is not comparable) were not
taken up. JV's cold read not answered.

**Render:** blocked earlier the same day because `pl2_exploreClimateHistory.R` had been
rerun (09:07, RUNALL from `main` d88e8eb); `ms/make_figures.R`, rerun by JV on `main` and in
scratch, gave byte-identical tables and figures, so no number in the manuscript moved.
Renders cleanly after JV's edits.
