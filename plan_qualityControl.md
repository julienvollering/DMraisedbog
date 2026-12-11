# Quality-control plan: spec diff and audit digest

Two checks, done in this order. They answer different questions:

- **Spec diff:** does `ms/ms.qmd` describe what the code does, and does it say enough
  for someone else to repeat it? Reading only, with no pipeline run.
- **Audit digest:** does the code do what it should? One rendered file holds
  intermediate counts, invariants and settings, so a full run can be reviewed in about
  15 minutes instead of by reading 28 knitted HTMLs.

The spec diff comes first because two of its products feed the digest: the list of
parameters the manuscript states, and the places where code and text disagree, which
show which invariants are worth asserting.

## What already exists (build on it, don't duplicate it)

| Mechanism | Where | What it covers |
|---|---|---|
| Settings registry | `R/config.R` `record_settings()` -> `output/pipeline_settings.csv` (116 rows) | Design constants per script |
| Summary diff | `R/RUNALL.R` `SUMMARY_FILES`, `diff_summary()` | Which result tables changed since the last run |
| Run manifest | `output/run_manifest.csv` | Script -> files written, timings, status |
| Manuscript guard | `ms/ms.qmd` setup chunk | Pipeline complete; tables not older than it |
| Numbers in prose | `ms/tables/*.csv`, `study_numbers.csv` | Prose numbers are read, not typed |

What is missing: (i) checks on *content* (counts, invariants), not only on change;
(ii) one place to read them; (iii) any check of the text against the code.

---

## Part A: Spec diff

### A0. Freeze the inputs

- Record one commit hash for the whole exercise. **JV decides which `ms.qmd`:** `main`
  currently has uncommitted edits to it. Commit them first or name the version to use.
- **Methods text** = `# Materials and methods` (ms.qmd l. 410-638) + **S1 Text** (data
  processing) + **S2 Text** (climate history). Copy them to `methods.md`, keeping the
  original line numbers as a margin so findings can cite them. Inline R stays as code:
  the reader must see `r fr(...)` as "a number the authors computed", not a value.
- **Code bundle** = the scripts listed in `RUNALL.R` + `R/config.R` + `R/functions.R`.
  No `R/archive/`.

### A1. Enforce blindness for real

The subagents in a Claude Code session inherit this repo's `CLAUDE.md` and memory,
which summarise the method (3 classes, DI on dynamic predictors only, bio10 axis). That
would contaminate the methods-only reader. So the readers run as **headless `claude -p`
sessions from directories outside the repo**, each holding only its own input files,
with `--allowedTools Read Write Glob Grep`. No repo, no `notebook.md`, no plans, no
memory, no git history. Each session also lists the files it opened, as a check.

```
<scratch>/specdiff/A_methods/   methods.md                      -> spec_methods.md
<scratch>/specdiff/B1 ... B5/   their scripts + config.R + functions.R -> spec_code_Bk.md
```

### A2. A shared spec format

Both sides write the same structure, one block per processing step:

```
### <id> <short name>
- section / script:      (ms line range, or file:line range)
- inputs:                (data, with CRS / resolution where given)
- operation:             (what is done, in a sentence or two)
- outputs:               (what is produced and passed on)
- parameters:            name = value [unit]  {stated | inferred | guessed}
- choices:               decisions a replicator must make; what was picked; {stated | guessed}
- randomness:            seeds, stochastic steps
```

The methods reader adds a final section, **"Questions I would have to ask the
authors"**. That section is the reproducibility verdict.

### A3. Readers

| Agent | Reads | Scope |
|---|---|---|
| A | `methods.md` only | Whole methods section, one agent for coherence |
| B1 | collateLyngstad, collateLyngstadExtent, rasterizePresenceAbsence, buildLandUseScreen, labelNorwayBlock | Survey data and the Norway block |
| B2 | downloadCHELSA, prepareCHELSATrace(+Series), prepareEPOCH2, prepareBaselineOffsets, collatePredictors | Predictors and palaeoclimate |
| B3 | buildEUdomain, buildEPMmask, buildEUterrain, collateEuropeanRaisedBog, sampleEUabsences | EU block |
| B4 | createModelingFrame, weightFeaturesDataPartitioning, freezeDIRuler, partitionDataByTopFeature, evaluate, predict, fitErrorProfiles, mapReliability | Model, CV, reliability |
| B5 | exploreOccupancy, exploreClimateHistory, interpret, compareScenarios, persistenceSeparation, calibrationCheck | Evidence lines and interpretation |

The code readers are told to describe what the code *does*, not what the comments say
it does. Where the two differ, they record both.

### A4. Alignment

Then one agent works **inside the repo**, with both specs and `pipeline_settings.csv`.
It aligns the steps and classifies each item:

| Class | Meaning | Usual fix |
|---|---|---|
| **Mismatch** | The manuscript says X; the code does Y | Fix the manuscript or the code |
| **Unstated, material** | The code makes a choice that changes results; the manuscript is silent | Add a sentence or an S Text line |
| **Unstated, immaterial** | Implementation detail | None |
| **Guessed** | The methods reader had to guess; the code shows whether the guess was right | Add it to the manuscript if wrong or consequential |
| **Text only** | The manuscript describes a step the code doesn't do | Fix the manuscript |
| **Parameter** | A value the manuscript states, checked against the settings registry | Feeds A5 |

Every finding cites `ms.qmd:<line>` and `R/<script>:<line>`, and gets a severity:
*changes results / changes interpretation / wording*. The alignment agent verifies
every Mismatch against the code itself before reporting it.

### A5. Deliverables (branch `qc-specdiff`)

- `review/specdiff/spec_methods.md`, `spec_code_B1..B5.md`: the raw specs, kept so the
  exercise can be rerun and compared after the manuscript changes.
- `review/specdiff_report.md`: the findings table, sorted by severity, with a column
  for JV to mark *fix ms / fix code / ignore*. Fixes go on their own branches.
- `review/ms_parameters.csv`: every parameter the manuscript states, with its ms line
  and the registry key it should equal. Was an input to the digest (B6) until
  2026-12-11; now a record of this run only (see B6, item 6).

Cost: 7 read-only agent sessions plus one alignment pass. Nothing under `output/` or
`data/` is touched, so this can run alongside a pipeline run.

---

## Part B: Audit digest

### Design

- **Read-only over `output/`**, a standalone document like `ms/make_figures.R`:
  `tools/audit_digest.qmd`, rendered from the repository root to
  `output/audit_digest.html`. The first version needs **no pipeline rerun**: it reads
  what the last run left behind.
- Every check is one row in a pass / warn / fail table, linked to the section that shows
  the detail. The top of the document is that table; nothing else needs reading if it
  is all green.
- `RUNALL.R` renders the digest at the end of a full run. That is a single added line;
  the summary-diff code moves into `R/functions.R` so both can use it.

### Sections

1. **Provenance.** The last run of each script from the manifest: status, time and
   duration. A freshness check: no script's outputs may be older than the outputs of a
   script it depends on (order taken from `RUNALL.R`).
2. **Settings.** The registry, grouped by script, plus agreement checks: settings
   shared between the two blocks must be equal (seed, absences per bog per class,
   land-use thresholds, bio10 stratum width). `PARTITION_AXIS`, `RESPONSE_LEVELS` and
   the scenarios are reported once.
3. **Lineage.** One table of row counts per class per block at each handoff:
   rasterised cells -> labelled Norway block / EU presences + absences -> pooled frame ->
   partitioned frame -> CV predictions -> production OOB. Each drop between steps
   either has a stated reason or is flagged.
4. **Invariants.** Candidates, to be confirmed against the code and extended from the
   spec diff's Mismatches:
   - `dataset` (and any other bookkeeping column) is absent from the predictor set of
     the production model and of every fold model.
   - Class levels and their order equal `RESPONSE_LEVELS` everywhere: frame,
     probability columns, raster layer names.
   - One presence row per 250 m cell; no cell is both presence and absence; no
     duplicated cell IDs in the frame.
   - Absence count per class per block = 25 x bog cells, within stated stratum
     rounding.
   - No absence lies in the EU exclusion mask or fails the land-use / water screen.
   - No NA in the frame's predictors; `gsp` < `MAX_PLAUSIBLE`.
   - DI ruler: every static (terrain, paleo) predictor has weight 0; the scaling and
     normalisation constant in the `.rds` equal those in `di_ruler_summary.csv`.
   - Partitions: fold bio10 ranges are ordered and don't overlap as the cut rule
     implies; each test row is predicted exactly once per arm.
   - Probabilities sum to 1 (tolerance 1e-6) in the CV predictions and in every
     projection raster; the rasters are EPSG:3035 with the expected extent and
     resolution.
   - Norway rows in the frame fall inside the reconstructed survey extent.
5. **Distributions.** Predictor ranges by block x class, with the future range beside
   them; NA counts per column; bio10 by fold; DI-ruler weight mass (static vs dynamic).
   Small tables, plus one or two plots where a table hides the shape.
6. **Manuscript tie.**
   - ~~Each row of `review/ms_parameters.csv` against the registry.~~ Retired
     2026-12-11: the table is a one-off record of the spec diff, so its line numbers
     and verdicts go stale as ms.qmd is edited. Rerun the spec diff before submission
     instead.
   - Each value in `ms/tables/study_numbers.csv` traced to the output file it comes
     from.
   - A grep of the manuscript prose (outside code chunks and inline R) for digits that
     look like results rather than labels (years, SSP names, figure numbers excluded).
     Hits are listed for review, not failed automatically.
7. **Change since the previous run.** The existing `diff_summary()` output.

### Phase 2: assertions inside the scripts

The digest finds problems after the run. Invariants whose failure would be silent and
expensive get a `stopifnot()` at the point where the object is written, so the run
stops there instead. Priority: `dataset` exclusion, class levels, probability sums, and
the DI static weights. These take effect at the next full run; **don't rerun only to
add them.**

### Deliverables (branch `qc-audit-digest`)

- `tools/audit_digest.qmd`, plus helpers in `R/functions.R` if they are shared with
  `RUNALL.R`.
- The one-line render call in `RUNALL.R`.
- A `notebook.md` entry saying where the digest is and what the first render found.

---

## Order of work

1. Write `methods.md` and the code bundles, and freeze the commit (JV picks the
   `ms.qmd` version).
2. Agents A, B1-B5 in parallel, headless and blind.
3. Alignment, then `specdiff_report.md` and `ms_parameters.csv`. **JV triages.**
4. Digest v1 over the existing outputs: sections 1-3, 5 and 7 first, then the
   invariants (4) as each is confirmed against the code, then the manuscript tie (6).
5. Phase-2 assertions for the top invariants.
6. Optional: rerun the spec diff after the manuscript fixes, to check that the
   "questions for the authors" list has shrunk.

## Open decisions for JV

- Which `ms.qmd` version the spec diff reads (A0).
- Whether the supplementary tables (S1-S9 Table), not only S1/S2 Text, count as part of
  the method description.
- Whether `review/` is committed (proposed: yes, the reports are plain markdown and
  their findings should outlive the session).
