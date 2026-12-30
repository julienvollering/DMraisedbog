# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

> Scope: durable conventions and architecture orientation only. Project *state*
> (what's being tried, what was superseded, active direction) lives in `notebook.md`
> (dated research log, newest entry on top) — not here.

## Project Overview

R-based research project modelling the distribution of raised bogs in Norway under
climate-change scenarios. One balanced 3-class random forest is trained on pooled
Norwegian and European data and projected over Norway, with a focus on feature-space
data partitioning for honest cross-validation, skill-versus-novelty reliability curves,
and extrapolation (area-of-applicability) analysis.

## Development Environment

- **Language**: R (prefer the native pipe `|>`)
- **IDE**: Positron (https///posit.co/products/positron/)

## Key Dependencies

- **Learner**: `randomForestSRC` (production); `randomForest` and `glmnet` only as
  cross-implementation checks on the variable-importance ruler; `MIAmaxent` for FOP plots
- **Distances**: `FNN` (nearest neighbours behind the dissimilarity index; the metric
  itself is implemented in `R/functions.R`, not taken from `CAST`)
- **Elevation (outside Norway)**: `elevatr`
- **Retired (scripts in `R/archive/`)**: `sabinaNSDM`, `biomod2`, `GeoThinneR`, `cluster`,
  `dbscan`, `RANN`, `ROCR`, `twosamples`, `furrr`

## Data Architecture

### Data Sources
- **Lyngstad dataset**: Historical raised bog mapping from Norwegian regions (2012-2023)
- **NiB (Norge i Bilder)**: Orthophoto database; defines the spatial extent of the Lyngstad survey
- **CHELSA**: Climate data (past: 1981-2010, future: 2071-2100)
- **EUNIS**: European habitat classification data
- **Natura 2000**: Protected-areas database
- **DTM50**: Norwegian digital terrain model at 50 m resolution (Norway only)

### Pipeline
`R/RUNALL.R` is the table of contents: it lists every script in dependency order, with a
one-line description each, and knits them to HTML. **If a script is not listed there it is
not part of the analysis** — retired and exploratory scripts live in `R/archive/`, and
RUNALL prints a warning for anything in `R/` that is neither listed nor archived.

**Logs.** Knitted HTMLs go to `output/logs/<script>.html` (latest knit of each script
only), RUNALL's console to `output/logs/RUNALL_console.txt`, and one row per script to
`output/run_manifest.csv` with the branch and commit it ran from. They live under the
shared `output/` so they survive the worktree that ran them. **Rerun a single script with
`Rscript --vanilla tools/knit_one.R R/<script>.R`**, never bare `Rscript`, or the rerun
leaves no log and no manifest row. A number in a log that a rerun will overwrite and that
someone may need later belongs in `notebook.md` first.

Stages: `pl0_` shared upstream (raw data, predictor stacks, the two labelled training
blocks), `pl2_` the production pipeline, `pl3_` reliability mapping (parallel to pl2, not
nested). **There is no `pl1_`** — those were the retired hierarchical cascade; the
pl2/pl3 names are kept so existing references in `notebook.md` and the script headers stay
valid.

### Key Data Files
- `data/DMraisedbog.gpkg`: Main GeoPackage of processed spatial layers
- `data/CHELSA/`: Climate predictor variables (past and future)
- `data/Lyngstad/`: Raw shapefiles from bog mapping projects
- `data/NiB/`: Orthophotos defining survey extent
- `output/predictors_*.tif`: Processed predictor rasters at different scales/projections
- `output/*_coords_*.csv`: Extracted presence/absence coordinates
- `output/pl0/`: EU domain, EPM mask, EU terrain, land-use screen, and the two training blocks
- `output/pl2/`: pooled modelling frame, partitions, CV results, production model, projections
- `output/pl2/di_ruler_production.rds`: the frozen DI ruler (weights + scaling + normalisation constant)
- `output/*_parts/`: cached per-country / per-tile warps — expensive to rebuild, do not delete

### Coordinate Reference Systems
- Norwegian data: EPSG:25833 (UTM 33N)
- Modelling space: EPSG:3035
- Global data: EPSG:4326 (WGS84) — transformed as needed

### Spatial Data Patterns
- Attribute filtering (e.g. `M_TYPE` containing "A" for raised bogs)

## Machine Learning Modeling Framework

**One pooled model, not a nested cascade.** European and Norwegian data are row-bound into
a single training frame with a shared 3-class response (`nonpeat` / `otherpeat` / `bog`),
and a `dataset` column that is bookkeeping only and must never enter a model as a
predictor. The hierarchical `rf_global` covariate was retired — see the header of
`R/RUNALL.R`.

1. **Learner**: one balanced 3-class `rfsrc()` (`case.wt = make.wt(y)`,
   `sampsize = make.size(y)`), argmax labels, no threshold to optimise. RFQ is two-class
   only and is not used.
2. **Data partitioning**: feature-space partitioning for honest cross-validation, cut along
   the top *materially shifting* predictor
3. **Projection**: Norway only, current and future, as a 3-layer probability simplex per
   scenario
4. **Reliability / extrapolation analysis**: DI-based, against a ruler frozen once from
   the production fit
5. **Skill is computed within one fitted model, then aggregated across models**; never over
   held-out predictions pooled from several models, which can show skill no model has
   (test: `tools/check_skill_aggregation.R`). Use `skill_by_model()` / `aggregate_skill()` in
   `R/functions.R`; the low-level metric functions refuse rows from more than one model when
   given `model`. Figures of cross-validated skill show each model's value.

### Key Algorithms and Parameters
- **Learner**: `randomForestSRC::rfsrc()`, balanced 3-class via `make.wt` / `make.size`
- **Distance metric**: VI-weighted Euclidean DI over *projection-dynamic predictors only*
  — static axes (terrain, paleo) cannot register projected change and would only dilute it

## Working with This Codebase

### Data Quality Considerations
- Apply appropriate quality filters (e.g. `DATAQUALITY == "G"` for Natura 2000)
- **Absence sampling**: both blocks draw absences by the same climate-stratified rule
  (`draw_stratified_absences()` in `R/functions.R`) and pass the same land-use / water
  screen; presences are one row per 250 m cell. Spatial thinning was retired with the
  archived `pl0_spatiallyThinCells.R`.

## File Patterns to Recognize

- Scripts prefixed `collate*`: data integration and standardization

## Code Style and Conventions

- **Native pipe** `|>` preferred.
- **Pipe usage**: use pipes inside function-call arguments only sparingly.
  - Prefer: `coords |> select(x, y) |> write_csv("output/coords.csv", append = FALSE)`
  - Over: `write_csv(coords |> select(x, y), "output/coords.csv", append = FALSE)`
- **Messages**: use `cat()` sparingly — for critical checkpoints only; otherwise rely on
  good workflow comments.
- **sessionInfo**: every script ends with a `# sessionInfo ####` top-level heading so it
  is documented in its knitted HTML in `output/logs/`.
- **Manuscript prose (`ms/*.qmd`): one sentence per line**, no fixed-width wrapping.
  Inline R and citations change line length on every rerun, so hard wrapping decays into
  ragged lines; with one sentence per line an edit touches only its own line and diffs
  read sentence by sentence. A run-in heading (`*Norway.*`) or caption title stays on the
  line of the sentence it introduces. When editing, put a new sentence on a new line
  rather than reflowing the paragraph. `tools/semantic_linebreaks.py <file>` reflows a
  file this way (it leaves YAML, code chunks, chunk options and HTML comments alone).
- **Manuscript wording (JV).** The reader is a peatland or vegetation ecologist who has read
  SDM papers but never fitted a random forest.
  - Technical terms allowed in the body, each defined at first use: cross-validation, recall,
    AUC, extrapolation, bio10, gdd10, offset from the training bogs, dissimilarity index,
    area of applicability, design-weighted prevalence, SSP1-2.6 / SSP3-7.0, and "RF" for the
    model (never "forest", which is the ecosystem). Not argmax, simplex or VIMP. Any other
    term: plain words, the Supplement, or ask JV.
  - Write the full name near its abbreviation in each section, not only at first use.
  - No conditionals in inline R: write the fixed word ("none") and guard it in `ms/_setup.R`.
  - Body: what a reader needs to trust a claim (the *what* and *why*). Supplement: what it
    takes to repeat the work (the *how*). Code only: seeds, tree counts, arguments.
  - The claims the paper argues are in `ms/shorten/claims.md`, the word budget in
    `ms/shorten/budget.csv` (count: `tools/ms_wordcount.R`).

## Deliverables

- **Do not create shareable artifacts unless explicitly asked.** Written output belongs in
  the repo as plain files — `notebook.md` for dated project state, a markdown file at the
  root for a plan while it is being worked on, knitted HTML in `output/logs/` for script
  output. Deliver in the terminal and in the repo; publishing to an external
  host is opt-in, on request only.
- **Finished plans and one-off reviews are deleted, not kept.** Before deleting one, move
  what is still open to `ms/OPEN_POINTS.md` (or `notebook.md`). Git keeps the rest: a
  `History: plan_x.md` line in a script, or a file named in an old notebook entry, can be
  read with `git show "$(git log -1 --diff-filter=D --format=%h -- <path>)~1:<path>"`.

## Git Workflow for Agents

Several agents may work on this repository at once. `main` is an integration branch that
only JV touches; everything else happens on task branches.

- **One task per branch**, named after the task, not the date. Never commit on `main`.
- **Default to the scratch worktree** (`.claude/worktrees/scratch`, `EnterWorktree` with
  `path`). Start each task with `git switch -c <task> main` from a clean tree, and end it
  committed and clean.
- **Check before you switch.** Run `git worktree list; git branch -vv --no-merged main`
  first. If scratch has uncommitted changes or another session is using it, don't switch
  it. Switching scratch hides the previous branch's files; they are safe in git, but say
  in your report which branch they are on.
- **A new worktree only for parallel or long-running work**: another agent is active in
  scratch, or the task (e.g. a pipeline run) would tie scratch up for hours. Name it after
  the task, and remove it with `tools/Remove-Worktree.ps1` once its branch is merged
  (invoke it as shown under External Tools: script execution is disabled on this machine).
- **Commit before stopping.** A session can end at any moment, and an uncommitted change
  is invisible to everyone else. Small commits, each a complete step, with a message that
  says what changed and why. Do not leave work only in the working tree.
- **Never merge into or push `main`.** Report the branch name and the commits when done;
  JV reviews and merges. Pushing a task branch is fine when asked.
- **`output/` and `data/` are shared state, not branch state.** They are gitignored and
  every worktree reads the same folders. Do not run pipeline scripts while another run is
  in progress; check for running `Rscript` processes first, and record any rerun in
  `notebook.md` (what was rerun, from which script, and why).
- **`notebook.md` is the coordination log.** Newest entry on top. Add an entry for any
  decision, rerun, or finding another agent would need to know about, and read the top
  entries before starting.
- **Manuscript figures** are built by `ms/make_figures.R`, run from the repository root.
  It reads pipeline outputs only and is deliberately outside `R/RUNALL.R`.

## External Tools

- Spatial CLI tools (e.g. `ogrinfo`) are available in bash.
- When running R from the CLI, use `Rscript --vanilla` (startup otherwise auto-loads
  mcptools and halts).
- **PowerShell scripts (`tools/*.ps1`) cannot be run directly**: the execution policy
  blocks them (`running scripts is disabled on this system`). Always call them through a
  fresh process with a per-call bypass, from the repository root, and write them this way
  whenever you suggest a command to JV:
  `powershell -NoProfile -ExecutionPolicy Bypass -File tools\Remove-Worktree.ps1 -Name <worktree>`.
  Don't change the machine's execution policy.
