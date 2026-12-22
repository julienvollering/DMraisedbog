# Plan: bring the code back in line with the Methods

Status (2026-12-22): **done for every section, on branch `codesync-audit`, for JV to review.**
The three rules below stay as the convention. What was decided is in
`ms/shorten/codecheck_{climatehistory,trainingdata,projection,crossvalidation}.md`, each ending
with open points for JV; `ms/CORRESPONDENCE.md` maps every manuscript item to its files and
scripts; stale outputs were moved with `tools/archive_outputs.R`. On JV's instruction
(2026-12-22) decisions were applied and documented rather than approved one by one, and one
branch covers all sections. The restoration scripts (`pl0_collateRestorationProtection`,
`pl2_restorationProtection`), missing from the table below, were included.

## Why

Found while JV read `R/pl2_exploreClimateHistory.R` against its Methods section: the code
still follows the plan it was written to (three containment definitions "reported together",
t*, a GCM-cell bootstrap, two supplementary figures), while the manuscript has since narrowed
to one main measure, a few sensitivities in S2 Text, and no t* or bootstrap. Each narrowing
was a deliberate decision, but only the prose was edited. The edits only ever went
plan -> code -> prose, and nothing compares code with prose. The shortening pass widens
the gap by design: the body gets thinner, the code stays the same.

## The three rules (from the 2026-12-17 discussion)

1. **A dropped result is dropped in code in the same commit, or tagged.** Every computation
   a script does is one of: *reported* (body, S-Text or S-Table: name the place),
   *tagged* (`# NOT REPORTED: <why it is kept>`, e.g. a diagnostic), or deleted.
2. **Script headers point to the manuscript, not to plan sections.** The header says what the
   script does and where each output is reported ("Methods: <section>; S2 Text *<paragraph>*;
   S7 Table; not reported: ..."). Plan section numbers (`3.5`, `3.3`) go, or move to one
   "History: plan_<x>.md" line.
3. **A code-reader pass, alongside the outside-reader pass.** Someone (an agent) reads the
   section's scripts against the section's text (body + its S-Text/S-Table) and lists, in both
   directions: things the code does that the text does not say, and things the text says
   that the code does not do (or does differently).

## Order of work, per Methods section

Rule 3 finds the discrepancies, JV decides on each, rule 1 applies the decisions, and rule 2
writes the header last, once the script has its final form.

1. **Code-reader pass** (rule 3). Output: a decision table in
   `ms/shorten/codecheck_<section>.md`, same format as the ledgers:

   | # | In code / in text | Where (file:line) | What | Proposed: report / tag / delete / fix text | Reason | JV |
   |---|---|---|---|---|---|---|

   The JV column starts as `ok`, and JV overwrites only the rows they disagree with.
   Include stale comments (a comment that says something the code no longer does) as rows.
   Include computations done in `ms/make_figures.R` and the `ms.qmd` setup chunk for the
   section, not only the `R/` script.
2. **JV decides** (the table).
3. **Apply** (rule 1). Delete or tag in the scripts; any "fix text" row goes to JV as a
   proposed edit (JV edits the Methods by hand).
4. **Header** (rule 2).
5. **Rerun if outputs changed.** A deletion can remove a column or a file that
   `ms/make_figures.R` or the setup chunk reads (e.g. the bootstrap's `lo`/`hi` in
   `climatehistory_coverage.csv`): grep the output names in `ms/` first. Rerun with
   `Rscript --vanilla tools/knit_one.R R/<script>.R`, then `ms/make_figures.R`, then render;
   check no other `Rscript` is running (shared `output/`), and log the rerun in `notebook.md`.
   Where possible, delete code whose outputs nothing reads, so no rerun is needed: the
   in-script figures, for instance.

One branch per section, e.g. `codesync-climatehistory`, so JV can review and merge each one
separately.

## Sections and the code behind them (draft; confirm in each step 1)

| Methods section | Scripts | Also |
|---|---|---|
| Study system, question and design | none (`R/RUNALL.R` as the table of contents) | |
| Raised-bog occurrence data: Norway | `pl0_collateLyngstad`, `pl0_collateLyngstadExtent`, `pl0_rasterizePresenceAbsence` | |
| Raised-bog occurrence data: Europe | `pl0_buildEUdomain`, `pl0_collateEuropeanRaisedBog` | |
| A three-class response (labels, screen, absence draw) | `pl0_buildAR50landMask`, `pl0_buildEPMmask`, `pl0_buildLandUseScreen`, `pl0_labelNorwayBlock`, `pl0_sampleEUabsences`, `draw_stratified_absences()` in `functions.R` | S1 Text |
| Predictors | `pl0_downloadCHELSA`, `pl0_prepareCHELSATrace`, `pl0_buildEUterrain`, `pl0_collatePredictors`, `pl2_createModelingFrame` | S1 Table |
| Model-free description | `pl2_exploreOccupancy` | design weights in `make_figures.R` / setup |
| Climate history | `pl2_exploreClimateHistory`, `pl0_prepareCHELSATraceSeries`, `pl0_prepareEPOCH2`, `pl0_prepareBaselineOffsets` | S2 Text, S7 Table |
| The model | `pl2_predict` | |
| Partitions and CV arms | `pl2_weightFeaturesDataPartitioning`, `pl2_partitionDataByTopFeature`, `pl2_evaluate` | S3 Table |
| Skill against warming | `pl2_fitErrorProfiles` | |
| Area of applicability | `pl2_freezeDIRuler`, `pl2_fitErrorProfiles` | |
| Projection and reliability mapping | `pl2_predict`, `pl2_interpret`, `pl2_mapReliability`, `pl2_calibrationCheck` | |
| Persistence under the milder scenario | `pl2_compareScenarios`, `pl2_persistenceSeparation` | |
| Software | every script's `library()` calls against the package list | cheap: do it last |

Suggested order: climate history first (the list below is half of step 1 already), then the
model-free description (its sibling), then the sections whose scripts are longest
(`pl2_evaluate`, `pl2_fitErrorProfiles`), the rest last.

## Climate history: what is already known (seed for its step 1)

From the 2026-12-17 reading of `R/pl2_exploreClimateHistory.R` against `ms.qmd`:

- Header (L14-32): headline is "a coverage CURVE ... t*", "three definitions reported
  together". The manuscript: hull is the main measure; own-past exceedance and the 95% HDR are
  sensitivities (S2 Text *Measures and sensitivities*, S7 Table); no t*.
- Definition 1b ("not drier") computed, not reported anywhere.
- `COVERAGE_THRESHOLD` / t* (L48-49, L456-470) computed, not reported.
- GCM-cell bootstrap (L409-432) computed with 90% bands, while S2 *Limits* says "the shares
  are descriptive, not estimates with a sampling error". **JV to decide: keep (tagged) or
  delete.** Check whether `make_figures.R` reads `lo`/`hi`.
- Stale comments: L413 "delta version only" (runs EPOCH-2 too); L263 "Delta version" (writes
  both records).
- In-script figures for slices and exceedance map (L566-612): dropped from the manuscript
  (plan_climateHistory.md, status); coverage and trajectory figures are superseded by
  `fig_climatehistory` in `make_figures.R`.
- The HDR (definition 3) is described in S2 only as "a 95% highest-density region of a kernel
  density estimate"; the code's choices (axes standardised by today's bog pixels, each pixel's
  weight spread over its window, nearest-node read-off) are not described. Probably fine for a
  sensitivity; JV to confirm.
