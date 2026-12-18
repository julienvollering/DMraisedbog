# Decision table: "Predictors" (M7)

Status (2026-12-18): **closed (266 -> 268).** 266 words before (fixed count), budget 150 (a guide
only; Methods is 3,980 against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. The section is listed under **C1** (the
model's inputs) and sets up two things later sections rely on: the **two scenarios** and
their roles (every Results section), and the split into **climate predictors that change in
the future and terrain/palaeoclimate that do not** (Area of applicability, S1 Text
*Dissimilarity index*; Which raised bogs persist, where "static predictors" are a
separation test).

What the rest of the paper already carries, so this section need not:
- S1 Table: every predictor with its description and source (including the 22 ka / NA rule
  for time since deglaciation and the 16 ka and since-deglaciation windows of the palaeo
  variables), whether it changes in the future, its projected shift and its importance.
  **Now rendered from `ms/tables/tblS_predictors.csv`** (see "S1 Table" below).
- S1 Text, *Predictor extraction*: the bilinear sampling of both blocks from the same native
  grids, the no-data rule for the five CHELSA variables, the elevatr tile resolution.
- S2 Text: the future climate of each pixel for the climate history (GFDL-ESM4, both SSPs).
- @tbl-software: elevatr, with its citation.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| P1 | "Each cell carried 43 predictors (S1 Table)." | C1 | B, merged with P2/P4/P5 into one sentence giving the three groups and their counts (32 climate, 2 terrain, 9 palaeo) | The reader needs the shape of the predictor set in one look; the groups matter later (static vs changing) | | ok |
| P2 | 32 climate variables from CHELSA V2.1, cited: the 19 bioclimatic variables and 13 BIOCLIM+ variables, cited | C1 | B, counts and citations | Source of the main predictors | | ok |
| P3 | The list of what the 13 BIOCLIM+ variables are (growing degree days and growing days, growing-season length, ..., snow cover and productivity) | C1 | S (S1 Table names each one) | *What exactly*, for the specialist; S1 Table already has a description per row. The one BIOCLIM+ variable the text uses, gdd10, is written out where it is used (allowed-terms rule) | | ok |
| P4 | Current climate 1981--2010; future 2071--2100 from GFDL-ESM4 | C1 | B | Every Results number depends on it | | ok |
| P5 | Two scenarios: SSP3-7.0, high warming, the focus; SSP1-2.6, strong mitigation, shows how sensitive the loss is to the degree of warming | C1, C7 | B | The roles of the scenarios are said nowhere else in Methods (Study system does not mention them) | | ok |
| P6 | Only one climate model (TODO(JV) comment: state the choice of GFDL-ESM4) | C1 | B, one clause with the reason, **for JV to supply** (see question 1) | A reviewer asks this on the first read; the comment does not count, the clause will (about 15 words) | | ok |
| P7 | Terrain: elevation and slope at 250 m, from the Norwegian 50 m terrain model [TODO cite DTM50] and from AWS terrain tiles via elevatr for Europe | C1 | B, the two variables and their two sources in one clause, citations kept; elevatr's role stays in S1 Text and @tbl-software | Data sources are cited where used; the tile details are already in S1 Text | | ok |
| P8 | "Nine palaeo variables were the same in every scenario (S1 Table)." | C1, C6 | B, as the static/changing split: terrain and palaeoclimate do not change in the future scenarios, the 32 climate variables do | Area of applicability and *Which raised bogs persist* lean on this split; it should be said once, here, in plain words | | ok |
| P9 | Time since deglaciation: Fennoscandian isochrones (Stroeven, cited) and the Alps ice-field simulation [TODO cite Seguinot] | C1 | B, one clause, citations kept | Source of a predictor that also bounds the climate history (S2 Text: "the time-since-deglaciation predictor (Methods)") | | ok |
| P10 | Cells outside both ice sheets set to 22 ka; cells under ice today undefined | - | S (S1 Table's description column has it; one sentence to S1 Text *Predictor extraction*) | *How*; no Result depends on it | | ok |
| P11 | The other eight: mean and sum of annual temperature and precipitation over the CHELSA-TraCE21k centennial slices, since deglaciation and from 16 ka | C1 | B shortened ("long-term means and sums of annual temperature and precipitation from CHELSA-TraCE21k, cited"); the two windows to S1 Table | The windows are *how*; S1 Table describes each variable | | ok |
| P12 | (missing) **Why terrain and palaeoclimate are predictors at all** | C1 | B, one sentence, **for JV** (question 2) | An ecologist asks why a climate projection carries static predictors; slope is the forest's most important predictor (S1 Table, S3 Table note), so the reader needs the reason (peat needs flat, wet ground; raised bogs need time since deglaciation to form) | | ok |
| P13 | "Both blocks are bilinear samples of the same native climate grids ..., with one no-data rule applied on the native grid before interpolation (S1 Text)." | C1 (design decision 3: both blocks built the same way) | S (S1 Text *Predictor extraction* says it in full); body keeps a pointer in P1 ("extraction in S1 Text") | A specialist's check of comparability; the reader of the body trusts "same source" | | ok |

**Terms not on the allowed list:** *bilinear* and *native grid* (P13: to S1 Text);
*centennial slices* (P11: to S1 Table). *SSP3-7.0 / SSP1-2.6*: not on the list, but they are
names, not jargon, and P5 defines them in plain words; propose adding them to the list
(question 3). No other term is added.

**Expected length:** about 110-130 words after the cut (P3, P10, P13 out; P1/P2/P7/P8 joined;
P11 shortened), plus about 15 for P6 and 20 for P12 if JV wants them: about 145-165.
Reading tests usually add 30-50% for sections that explain reasoning; this one mostly lists,
so expect less.

**Supplement moves:** P10 to S1 Text *Predictor extraction* (verbatim first). P3 and the
windows of P11 are already in S1 Table's descriptions, so nothing moves for them. P13 is
already in S1 Text in full; the body sentence is cut.

## Questions for JV

1. **P6, one climate model.** Why GFDL-ESM4 only? Options: (a) say it is one of the CHELSA
   CMIP6 models with low climate sensitivity among the five (if that is the reason) and so
   conservative for loss; (b) say the analysis is comparative across scenarios and that the
   spread among climate models is not explored (a stated limitation, maybe Discussion); (c)
   leave the TODO for now.

> Yes, its reason (a). State that. Can use @rahimpourasenjanUnderstandingInfluenceHot2023 to show it is not a "hot" model. 

2. **P12, why terrain and palaeoclimate.** One sentence, or nothing? Proposed sense:
   "Terrain and time since deglaciation (with the climate since then) were included because
   peat accumulates on gentle slopes and raised bogs need millennia to form; both are fixed
   in the future, so the projection changes only through climate."

> Ok, a short sentence along the lines of: "Terrain and paleoclimate were included to allow the the learner to account for missing raised bogs in places with suitable climate (e.g. steep slopes or areas that were glaciated too recently)."

3. Add *SSP3-7.0* and *SSP1-2.6* to the allowed terms (defined once here)?

> Yes

4. **Supplement tables are not in the PDF** (see below). Decide how the Supplement is
   produced: a separate `ms/supplement.qmd` rendered to its own PDF (PLOS and most journals
   want SI files separately), or another route. This is for the Supplement rewrite stage,
   not for M7.

> YEs, we should probably put the supplement in a separate file. The only counter aurgument is that I sometimes like cross-references in the same file for quick navigation. But coauthors may find separate files as or more convenient and journals like separate. Note that I am not at all attached to the PLOS template, I just chose it because it had line numbers. I've now noted initial submission guidelienes for GCB in notebook.md, and would like to hear your suggestion for a different (or plain Quarto) PDF rendering. I've been rendering to HTML for my own purposes.

## Cold-read questions for JV (optional)

1. Which predictors change between the current and the future projection, and which do not?
2. What is SSP1-2.6 for in this paper?

## S1 Table (2026-12-18)

JV noted that the S1 Table referenced in the text did not seem to exist. Found:
- `ms/make_figures.R` builds `ms/tables/tblS_predictors.csv` (43 rows), but `ms.qmd` only
  *described* S1 Table, with no chunk. Added a chunk (`tbl-predictors`) that renders it,
  following S3 Table: the two identical CSV columns (`changes_under_scenario`,
  `in_distance_metric`, both from the same `dynamic` flag) shown once, the projected shift
  as "--" for static predictors, and a rewritten note: the shift is the mean change to
  2071--2100 (SSP3-7.0) **at the Norwegian training cells, in SD of the pooled training
  frame** (checked in `identify_dynamic_predictors()`, `R/functions.R`); importance is the
  production forest's permutation importance (`R/pl2_predict.R`, `importance = TRUE`),
  single fit, not the five-seed median behind the DI weights.
- **But the PLOS PDF shows no Supplement table at all.** The template's filter
  (`_extensions/quarto-journals/plos/filter.lua`) keeps only the title and the first
  paragraph of each `.supp` div and drops the rest; S3 Table's chunk has been dropped the
  same way all along. `ms.html` is stale (only `plos-pdf` is rendered). So the S1 Table
  chunk is correct but not visible until the Supplement is produced on its own (question 4).
- Same gap: **S2 Table** (partitions) is described only; `ms/tables/tbl_partitions.csv`
  exists. Left for M9.
- Render: 16 "Only two paragraph" errors (15 before; one more from the S1 Table div, which now holds a table);
  the `@fig-natura2000` warning as before. PDF produced.

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

## JV's decisions (2026-12-18)

All rows ok. Q1: reason (a), cite @rahimpourasenjanUnderstandingInfluenceHot2023 for "not a
hot model". Q2: one sentence, JV's sense (terrain and palaeoclimate let the model account
for raised bogs missing where the climate suits them: steep slopes, recent deglaciation).
Q3: SSP3-7.0 and SSP1-2.6 added to the allowed terms (plan, section 1). Q4: Supplement to a
separate file; PLOS template not needed (chosen only for line numbers); JV asked for a
suggestion for PDF rendering (GCB initial-submission notes in `notebook.md`, 2026-12-18).

**Departures when applying it:** the GCM TODO comment removed (answered in the body). P10
moved to the head of S1 Text *Predictor extraction*, reworded to stand alone ("between the
dated isochrones"). **To check (JV):** "the lowest climate sensitivity of the five in
CHELSA" rests on published ECS values recalled, not looked up (GFDL-ESM4 about 2.6 K;
MPI-ESM1-2-HR 3.0, MRI-ESM2-0 3.1, IPSL-CM6A-LR 4.6, UKESM1-0-LL 5.3), and on CHELSA V2.1
offering exactly these five; also that the cited paper's screen leaves GFDL-ESM4 out of the
hot set.

266 -> 246 after the cut.

## Outside reader (step 4)

**Round 1** (246 words; (a) sure, (b) sure, (c) sure for slope and deglaciation,
**guessing** for the palaeo temperature and precipitation). Fixed: which kinds the 13
BIOCLIM+ variables are, and "with future projections" (read as if the 19 had none; now a
short gloss); "long-term means and sums" (over what period; the count did not add to nine:
now "eight ... since deglaciation and since 16 ka"); "least sensitive to greenhouse gases"
and "conservative" in which direction (now climate sensitivity, glossed, and "the projected
loss ... understated"); "AWS" spelled out, with the 250 m averaging. 246 -> 277 (of which
about 13 are the two TODO citation placeholders).

**Open, for JV:** why the palaeo *means and sums* explain missing bogs (JV's sentence covers
slope and recent deglaciation only); no word on collinearity or variable selection among 32
climate variables (the reader, as an SDM reader, would object; the forest uses all 43, and
*The model* does not say why); a possible step at the Norway/Europe border from two terrain
sources (the blocks do not share a border in the training frame, so not taken up).

> Added a brief sentence to this section on collinearity

**Round 2** (277 words; (a), (b) sure, (c) fairly sure: the intended reason). Fixed: "the
five in CHELSA" (five what: now climate models); the since-deglaciation window varies by
cell (now "each cell's centuries"); "and with it the projected loss ... understated"
dropped (the reader objected that loss need not track warming, since precipitation change
does not scale with climate sensitivity: the claim is now about the warming only). 277 -> 277.

**Open, not taken up** (reviewer-level): why 16 ka; the value of never-glaciated European
cells (22 ka; S1 Text and S1 Table say so); whether slope is computed at 250 m in both
blocks (it is: "elevation and slope at 250 m"; S1 Text gives the order); one GCM leaves out
the spread between models (a Discussion limitation, if JV wants it); **collinearity among
the 32 climate variables, raised by both rounds**: an SDM reader expects a word on it
(random forests tolerate collinear predictors for prediction, but importance is shared
among them, which matters for S1 Table and the DI weights). For JV: a clause in *The
model*, or nothing.

## Cold-read questions for JV (optional), as above.

## JV's edits and close (2026-12-18)

277 -> 268. JV replaced the "hot model" clause and its citation with
@tokarskaWarmingTrendConstrains2020 for the climate sensitivity ranking; added a sentence
on collinearity (accuracy unharmed within a maintained correlation structure, importance
may be affected; three citations); named EU-DEM (30--90 m, via the AWS terrain-tiles
registry) for Europe; filled in the Seguinot citation; dropped the DTM50 citation
placeholder, crediting the Norwegian Mapping Authority's DEM in the Acknowledgements (CC BY
4.0). Cold read not answered.

**Render:** clean for this section; all five new keys resolve. The `@fig-natura2000`
warning and the PLOS "two paragraph" errors as before.

**Reported to JV, not changed:** the new Acknowledgements sentence shares a line with the
NLOD sentence (one sentence per line) and has no final full stop.
