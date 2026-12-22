# Plan: revise the skill evaluation (metrics pooled across models)

Status (2026-12-22): **done; section 8's TODO is complete, branch `skill-revision` waits for
JV's review and merge.** Section 8 (F1-F7) is the design in force; sections 2 and 7 are the
history behind it. Results in `notebook.md` 2026-12-22.
Worked in the scratch worktree (not a new one), branch `skill-revision`, cut from `ms-shorten` (which carries the manuscript text, Table 3's
raised-bog AUC and the redrawn Fig 4B this plan builds on). `ms-shorten` pauses at M9/M10
(JV's edits committed, section not closed) until this plan reaches stage 6.

## 1. What is wrong, and how sure we are

**The error.** `R/pl2_fitErrorProfiles.R` computes each offset bin's skill over the held-out
predictions of all the forests that score the bin, pooled into one set of rows. A metric
computed over pooled rows describes the *mixture* of forests, not a forest. When the forests
differ and contribute different shares of raised-bog rows and of absence rows to a bin, the
pooled numbers can show skill no forest has (Simpson's paradox).

**Evidence** (2026-12-21, from `output/pl2/predictions_cv_topfeature.csv`; the pooled
values reproduce `error_profiles_by_bin.csv` exactly; details in `notebook.md` and
`ms/shorten/ledger_cvarms.md`). Warm bin (bin 8), pairwise arm:

| Forest trained on | Scores partition | Raised-bog rows | Recall | FPR | AUC |
|---|---|---|---|---|---|
| 1 | 5 | 372 | 0.75 | 0.88 | 0.42 |
| 1 | 4 | 305 | 0.83 | 0.82 | 0.62 |
| 2 | 5 | 169 | 0.02 | 0.13 | 0.56 |
| 3 | 5 | 53 | 0.00 | 0.00 | 0.45 |
| 4 | 5 | 33 | 0.00 | 0.00 | 0.50 |
| Pooled (Fig 4, S5 Table, the map) | | 932 | 0.57 | 0.36 | 0.69 |

No forest discriminates; the coldest-trained forest calls nearly everything raised bog, the
others nearly nothing. It supplies 73% of the bin's raised-bog rows but 37% of its absence
rows, so pooled recall exceeds pooled FPR. All bins, pairwise, pooled vs equal-weight mean
over forests:

| Bin | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| Recall, pooled / per forest | 0.19 / 0.09 | 0.14 / 0.08 | 0.18 / 0.14 | 0.24 / 0.21 | 0.45 / 0.48 | 0.33 / 0.26 | **0.51 / 0.23** | **0.57 / 0.20** |
| FPR, pooled / per forest | 0.08 / 0.07 | 0.04 / 0.05 | 0.04 / 0.04 | 0.05 / 0.06 | 0.09 / 0.18 | 0.16 / 0.16 | 0.21 / 0.18 | 0.36 / 0.26 |
| AUC, pooled / per forest | 0.68 / 0.64 | 0.70 / 0.60 | 0.70 / 0.64 | 0.76 / 0.73 | 0.81 / 0.78 | 0.66 / 0.63 | 0.69 / 0.59 | **0.69 / 0.51** |

**How sure.** Certain that the pooled warm-bin values describe no forest (the per-forest
table is unambiguous). What survives: the false-positive rate rises with warming in every
aggregation. What does not: the rise of recall in bins 7-8, and AUC "about as well as in
the coldest bins" (per forest it falls to chance in the warm bin, as in the
leave-one-partition-out fold that holds out partition 5: 0.52). The equal-weight mean is
itself one choice and noisy where a forest has few rows (33 raised-bog rows), which is why
stage 2 decides the aggregation, not this table.

**What it touches.** Fig 4 (both panels), S5 Table, the map's expected recall and FPR layers
(`pl2_mapReliability.R` interpolates the pooled curves), Results R1 (*Reliability*), R5
(*Skill against warming*), Discussion (ii), claims C5 (second half) and C6, M10 Methods.
Not touched: Table 3 and S3 Table (means over folds of per-fold metrics: one forest each),
R4's held-out-warm-partition test (single forests), the LOPO reference lines (one or two
forests per bin; little change).

## 2. Design decisions (JV decides before any code; one table, default marked)

The pairwise arm was chosen so that every bin has several forests for an interval. Stage 1
shows those forests are so unlike each other that the interval mostly measures which forest
was asked. So revisit the design, not only the aggregation.

| # | Question | Options | Proposed |
|---|---|---|---|
| D1 | Unit of computation | (a) per model within bin, then aggregate; (b) pooled (current) | **(a), not negotiable**: the error itself |
| D2 | Aggregation over models | (a) equal weight; (b) weighted by rows of the rarer class; (c) median | (a), with a minimum per model-bin (D5); report the per-model spread |
| D3 | Calibration arm | (a) pairwise (current); (b) **cumulative**: train on partitions 1..k, test on k+1..5 (warm side), mirrored 5..k for the cold side, 4 + 4 forests; (c) leave-one-partition-out only, no intervals | **(b) as the main arm, (a) and (c) as sensitivities.** Pairwise forests train on one partition, and partitions 2-4 are 0.3-0.5 °C wide on bio10: they cannot learn the temperature response the projection extrapolates. Cumulative forests learn the gradient from the cold end and are asked to extend it, which is what the production model does under warming; their training sets grow towards the production model's |
| D4 | Offset reference | (a) median of the model's training bogs (current); (b) beyond the model's warmest training bog (edge); (c) distance to the nearest training bog (JV, round-2 reader) | Compute (a) and (b), decide on the plots; (c) as future work (JV, 2026-12-21). Under (a), +2 °C means different things for a narrow-band and a full-range model (reader's objection). JV: I meant (b) edge as described here. But I agree with the proposal to compute both. |
| D5 | Bins | (a) 8 equal-count bins on pooled rows (current); (b) fixed edges in °C chosen before looking (e.g. < -1, -1-0, 0-1, 1-2, 2-3, > 3), aligned with where the projection sits; (c) a smooth per model (logistic GAM of called-bog on offset), averaged | (b), with a minimum of 30 raised-bog and 30 absence rows per model-bin to enter; bins that fail say so. Equal-count bins on pooled rows are part of the problem: they are equal in rows, not in models |
| D6 | Uncertainty | (a) bootstrap over models (current; 4-5 units); (b) show each model's value (points or range), no interval; (c) both | (b): with 4-5 models a bootstrap is coarse (JV, 2026-12-21: "intervals not very convincing"); the spread between models is the honest uncertainty |
| D7 | Absence composition along the axis | (a) one FPR (current); (b) FPR by class (non-peat, other peatland) and by block in S5 | JV: (a) only. (b) may be added to the pipeline to save having to rerun later, but not to be addressed anywhere in the text until found necessary. |
| D8 | Metrics | raised-bog AUC, recall, FPR (decided 2026-12-21, `ledger_cvarms.md`) | unchanged; AUC only where a model-bin has both classes |
| D9 | AoA threshold | Tukey fence over held-out DI of the calibration arm | Recompute on the chosen arm; DI is a per-row distance to that row's own training set, so pooling rows is legitimate here, but the arm changes the distribution: report old and new threshold |
| D10 | Map layers | interpolate the aggregated curves at each cell's offset (current method) | unchanged method; values change. End bins extend as now |

Stage 2 deliverable: the table above with a JV column (default `ok`), as for the ledgers.

## 3. Stages (one commit or more each; tick when done)

- [x] **0. Set up.** New worktree and branch `skill-revision` from `ms-shorten`
      (`git worktree list; git branch -vv --no-merged main` first). Check no pipeline run
      is in progress (`tasklist /FI "IMAGENAME eq Rscript.exe"`; the `btw` MCP server is one).
      Record in `notebook.md` that the reliability outputs are being rebuilt.
- [x] **1. Future-proofing first (tests before the fix).** See section 4. Write the test
      that fails on the current code, commit it failing (`tools/check_skill_aggregation.R`).
- [x] **2. Decisions.** (D4 still open: decided on the stage-3 plots.) JV fills in section 2's table. Optional, cheap, before deciding:
      a scratch script (not in RUNALL) that draws the per-model curves for D3 (a)/(b)/(c)
      and D4 (a)/(b) from the saved predictions; **D3 (b) needs new fits**, so for it only
      the design is decided here and the fits run in stage 3.
- [x] **3. Pipeline.** `pl2_evaluate.R` (cumulative arm), `pl2_fitErrorProfiles.R` (edge
      offset), `pl2_mapReliability.R` (curve read only beyond the edge; `inside_range`
      layer), `pl2_compareScenarios.R`, `pl2_persistenceSeparation.R` (scale check). In order, each through `tools/knit_one.R` (never bare `Rscript`):
      - `R/pl2_evaluate.R`: add the cumulative arm if D3 (b); write per-model predictions as
        now (they already carry `train_partition`). Check its run time first: it refits.
      - `R/pl2_fitErrorProfiles.R`: per-model metrics per bin through the new function
        (section 4), aggregation per D2, bins per D5, uncertainty per D6; keep writing the
        per-model table (`error_profiles_by_model.csv`), not only the aggregate. Remove the
        cluster bootstrap if D6 (b); the guard `MIN_MODELS_FOR_CI` becomes the per-model-bin
        minimum.
      - `R/pl2_mapReliability.R`: no method change (D10); rerun; compare old and new layers
        at the mapped bogs (`reliability_at_lyngstad.csv`).
      - Downstream in RUNALL order only if they read these outputs
        (`pl2_compareScenarios.R`, `pl2_calibrationCheck.R`: check with grep first).
      - Record every rerun in `notebook.md` (script, why, old -> new key numbers).
- [x] **4. Audit the rest of the pipeline for the same pattern** (section 5). Fix what
      is found in the same branch, or list it for JV if it changes a Result.
- [x] **5. Figures and tables.** `ms/make_figures.R`: Fig 4 from the per-model table
      (aggregate line plus each model's points, per D6), S5 Table per-model counts and
      spread, by-class FPR (D7). `study_numbers.csv` keys renamed where their meaning
      changes (do not keep a key whose definition changed under the old name).
- [x] **6. Manuscript.** Rewrite, in this order, against the new numbers: M9/M10 (arm,
      offset, bins, aggregation, uncertainty; one sentence on why skill is computed per
      model), R5, R1, Discussion (ii), the Fig 4 caption, S5 note, S1 Text *Dissimilarity
      index* if the AoA threshold moved. Revisit claims C5 (drop or rephrase "ranks raised
      bogs about as well") and C6 in `ms/shorten/claims.md`, for JV. Guards in `_setup.R`
      for every new fixed word. Then the `ms-shorten` workflow resumes for M9/M10 (outside
      reader, JV's edits, close).
- [x] **7. Close.** Full render (HTML, PDF, docx), `tools/audit_checks.R`, word counts;
      `notebook.md` entry with old -> new for every changed number in the manuscript;
      update `CLAUDE.md` (section 4, item 5) and memory `pl3-evaluation-approach`.

## 4. Future-proofing: make this mistake hard to repeat

1. **One function computes skill, and it refuses mixed models.** In `R/functions.R`, a
   `skill_by_model(pred, model, by)` that groups by `model` (and `by`, e.g. bin) before any
   metric, returns one row per model-group, and has no pooled path. The low-level
   `calculate_metrics()` / `calculate_ovr_auc()` gain a `model` argument and
   `stopifnot(length(unique(model)) == 1)`. Every script that scores held-out predictions
   (`pl2_evaluate.R`, `pl2_fitErrorProfiles.R`, `pl2_persistenceSeparation.R`,
   `ms/make_figures.R`'s Table 3 AUC) calls it; grep shows no other metric calls.
2. **A test that would have caught it** (`tools/check_skill_aggregation.R`, run by
   `tools/audit_checks.R`): synthetic held-out predictions from two chance-level models,
   one calling everything positive and one nothing, with different class shares in one
   bin. Pooled AUC is well above 0.5; the test asserts the pipeline's aggregate is within
   0.05 of 0.5 and that recall minus FPR is about 0 per model. Also a test that the
   function stops on rows from two models.
3. **A run-time composition check** in `pl2_fitErrorProfiles.R`: per bin, the share of
   raised-bog rows and of absence rows from each model, written out, and a warning in the
   knitted log when they differ by more than 20 points (the warm bin: 73% against 37%).
4. **An independent re-derivation** in `tools/audit_checks.R`: recompute every skill
   number the manuscript quotes (Table 3, S3, S5, the R1/R5 inline values) from
   `predictions_cv_topfeature.csv` with a few lines of base R, separately from
   `functions.R`, and compare (as the VI ruler is cross-checked with a second
   implementation).
5. **A convention in `CLAUDE.md`** (Machine Learning Modeling Framework):
   "Skill metrics are computed within one fitted model and then aggregated across models;
   never over predictions pooled from several models (they can show skill no model has).
   Figures of cross-validated skill show each model's value." And a memory note.
6. **Figures show the models**, not only an aggregate, so heterogeneity between forests is
   visible to us and to reviewers (D6).

## 5. Audit list: the same pattern elsewhere

Check each; for each say pooled or per model, and the effect if pooled:
- `R/pl2_persistenceSeparation.R` `block_cv_auc()`: assembles out-of-fold predictions from
  several fold forests and computes one AUC (S9 Table; Results *A milder scenario*:
  "a forest given only gdd10 keeps a cross-validated AUC of ..."). **Same pattern.**
  Per-fold AUC then mean; the blocks are small, so check minimum sizes.
- `R/pl2_evaluate.R`: fold metrics are per fold (one forest): fine. Its `above`/`below`
  slices too. Confirm.
- `ms/make_figures.R`: Table 3 raised-bog AUC is per fold (2026-12-21): fine.
  `band_bog_rows_*` are counts: fine.
- `R/pl2_fitErrorProfiles.R` DI curves (`profiles_di`, `reliability_curve_di.png`) and the
  separation layer: same pooling; rebuilt with the offset curves.
- `R/pl2_calibrationCheck.R`, `R/pl2_predict.R` OOB metrics: one forest each; confirm.
- `R/pl2_weightFeaturesDataPartitioning.R` / `pl2_freezeDIRuler.R`: importance is a median
  over five seeds of one design (not held-out skill): out of scope, note only.

## 7. Decisions after the first rerun (2026-12-21; supersedes section 2 where they differ)

Recorded so a new session can resume from here. JV = decided by JV; proposed = Claude's
design choice, made before seeing the results it governs, open to JV.

| # | Decision | Who | Why |
|---|---|---|---|
| E1 | Rows of section 2 without a JV note are `ok`: per-model skill (D1), equal-weight mean (D2), range over models instead of a bootstrap (D6), raised-bog AUC / recall / FPR (D8) | JV (default) | |
| E2 | D4: offset from the **warmest** training raised bog (edge), production reference 18.05 °C. The median reference is still profiled for comparison | JV | Under the median reference +2 °C means different things for narrow and full-range models; under it the SSP3-7.0 bogs fell beyond every estimated bin |
| E3 | D7: one FPR in the text. By-class and by-block FPR are written by the pipeline (`error_profiles_by_model.csv`) but not reported until found necessary | JV | |
| E4 | Persistence block CV (`pl2_persistenceSeparation.R`): the pooled `block_cv_auc` stands and stays quoted. Checked: the block forests share a scale (cross-forest SD of a polygon's OOB score 0.000-0.016; mixing forests block by block changes AUC by -0.011 to +0.025). Within-block AUC kept as a diagnostic only | JV asked for the check; result settles it | Pooling is wrong only when the models score on different scales |
| E5 | **No skill value for cells inside the production model's range** under the first design; superseded by E6 for inside-range cells. SSP1-2.6 bogs (edge offset -1.68) stay inside the range | JV | |
| E6 | **Inside the range (edge offset <= 0): skill from the LOPO forests that hold out an interior partition** (all-but-2, -3, -4). Their held-out rows lie inside their training range (edge offsets -3.05 to -2.1). One value for the whole inside regime: per model over all its held-out rows, mean over the 3 models, range between them. No new CV design | JV ("I don't want yet another CV design to explain") | Pairwise and cumulative never hold out a row inside its own model's range; these LOPO folds do |
| E7 | **Beyond the range (edge offset > 0): warm-truncation arm**, the calibrating arm. Forests trained on every row with bio10 < t, scored on every row with bio10 >= t, warm side only, t = 15.95, 16.25, 16.5, 16.75, 17.0 °C (5 forests; training raised bogs 1,494-1,831 of 1,864; held-out raised bogs 370-33). Same family as the cumulative arm, with the thresholds moved into the warm partition | JV (after Claude's recommendation) | The cumulative arm's low thresholds (14.95-15.65 °C) give long reach but forests that saw only the coldest bogs; they over-call raised bog and drive the spread ("overtorqued"). Held-out bogs at t <= 17 still cover the SSP3-7.0 mapped bogs (q10-q90 edge offset -0.84 to +1.25); FPR needs only absences, which reach +3 °C at every t |
| E8 | Cumulative and pairwise arms kept as **sensitivities** (Supplement), not drawn in Fig 4. Dropping them is tempting and may follow | JV | |
| E9 | **Per-metric eligibility** in `aggregate_skill()`: a model-bin enters recall with >= 30 raised-bog rows, FPR with >= 30 absence rows, AUC and the macro summaries with both | proposed | Otherwise the FPR curve stops where held-out bogs run out, not where the map needs it (+3 °C) |
| E10 | Bins beyond the edge: 0.5 °C from 0 to 2, then 2-3 and > 3; below 0 (sensitivity arms only) -3, -2, -1, 0 and an open end | proposed | Held-out bogs reach only +1.07 to +2.1 under truncation; 1 °C bins would leave a two-point curve |
| E11 | AOA threshold: Tukey fence over the held-out DI of the rows the map is calibrated on (truncation arm plus the interior LOPO folds); the other arms' fences reported alongside (2.16 before) | proposed | D9 said "the calibrating arm"; the map now reads two |
| E12 | Map (D10 revised): offset > 0 interpolates the truncation curve per metric over the bins with an estimate (clamped at the ends); offset <= 0 takes the inside-range value (constant). `inside_range` layer kept. The recall band is the range over models where >= 2 entered | proposed, follows E6/E7 | |
| E13 | Fig 4: inside-range value left of 0 (per-model points and mean), truncation curve right of 0, both scenario bands of the mapped bogs; Table 4 per arm | proposed | |
| E14 | "Skill against warming" (Results) to be refocused on SSP3-7.0; keep the SSP1-2.6 band in Fig 4 so a reader sees where those bogs sit | JV | A reviewer would ask for it |

Open after the two-regime run (for JV):

| # | Question | Note |
|---|---|---|
| E15 | Keep E11 (AOA fence over the rows the map reads, 1.14) or the old fence (2.16)? | With 1.14, 1.5% of the domain under SSP3-7.0 is outside the AOA (was 0.001%); mapped bogs and persistence cells unaffected. Production-like truncation forests sit closer to their held-out rows, which is the situation of the production model, so the lower fence is arguably the more faithful one |
| E16 | The warm-bin reading reverses: production-like forests withhold raised bog beyond the edge (recall 0.23-0.26, FPR 0.10-0.19 at 0-1 °C), where the cold-trained cumulative forests over-called it (recall 0.69, FPR 0.49 on the same rows). Discussion (ii), claim C5 (second half) and C6 change: under SSP3-7.0 the non-peat verdict is weaker evidence, not stronger | For stage 6 |

Decisions and findings, 2026-12-22 (after JV saw the two-regime Fig 4):

| # | Decision / finding | Note |
|---|---|---|
| E17 | JV: the step at offset 0 in the two-regime Fig 4 is implausible (too optimistic just inside, too pessimistic just outside); offset alone is too simple a measure of difficulty | Partly drawing (inside value measured at -3.1 to -2.1, drawn flat to 0 across a 2 C gap with no data), partly real: at the same offset, forests with edges mid-range score AUC ~0.8 and forests with edge ~16 C score ~0.6, and recall/FPR at argmax depend on the training mix (pairwise:2 vs cumulative:1..2, same rows, AUC 0.80/0.76, recall 0.52/0.95) |
| E18 | JV: cumulative arm to the supplement only; continue with truncation | Supersedes E8 for cumulative |
| E19 | Tried: skill ~ s(offset from forest edge) + s(bio10) (+ s(offset from median)), binomial on rows (recall, FPR), beta on per-forest bins (AUC), forest random effect. **Not identified**: concurvity 1.00 with the forest effect (offset = bio10 - a per-forest constant), 0.98-1.00 without it; the production-line curves are artefacts (recall -> 1 beyond the edge). Structural reason: every map cell lies on edge = 18.05; the only forests with that edge (interior LOPO) are scored at 15-16 C. Raised bogs warmer than ~16.75 C are scored (below-15.95 scores all 370 up to 18.05; below-17.00 the 33 above 17), but they are few (55 above 16.75, 9 above 17.25: no 0.25 C bin reaches 30 per forest), and only forests with edges <= 17 C can score them, never one with edge 18.05. Recall beyond the production edge is unmeasurable in any design (no raised bogs are warmer than 18.05 C). FPR, by contrast, depends on absolute bio10 far more than on the forest's edge (forests of all edges agree; peak ~0.6-0.8 at 17.5-18.2 C, ~0 beyond 20 C; *corrected 2026-12-22: not beyond 20 C, where the forest trained below 15.95 C calls 79% of absences raised bog*) | `R/archive/explore_skillGAM.R`, `output/pl2/gam_identification_check.png` |
| E21 | JV: show in the paper that skill follows absolute bio10 more than similarity to the training data. Implemented in `pl2_fitErrorProfiles.R` (per-row binomial GAM, s(axis) + forest random effect, axes bio10 / offset / DI; `error_profiles_axis_comparison.csv`) and `ms/make_figures.R` (`fig_skill_bio10`, `fig_skill_axes`). FPR: bio10 best for the map's forests (deviance explained 0.24 vs 0.15 offset, 0.17 DI) and for warm-side rows of all forests (0.42 vs 0.37 / 0.37); on all rows of all forests offset ties bio10 (0.397 / 0.394) and DI wins recall (narrow forests scored on both sides). Recall cannot discriminate the axes (two clusters of rows). Inside the range the per-forest curves step at partition boundaries: each interior LOPO forest scores only its own partition and they differ in FPR by up to ~0.3, so forest identity (operating point) is a second driver | 2026-12-22; map not rerun |
| E22 | Recall-first robustness check, `R/pl2_thresholdSensitivity.R` (in RUNALL after compareScenarios). Scores are balanced vote fractions, not probabilities: cutoffs are placed by the production model's OOB recall/FPR. Same cutoff today and future. Result: loss holds until the cutoff inflates today's raised-bog map several-fold (SSP3-7.0 cells keep the label: 0% at argmax (OOB FPR 0.05), 1.5% at cutoff 0.3 (FPR 0.08, 1.5x area), 13% at 0.2 (FPR 0.12, 2.5x), 69% at 0.1 (FPR 0.20, 6x)). Median polygon bog score 0.99 today (near in-sample), 0.31 SSP1-2.6, 0.11 SSP3-7.0. Lost cells go 94-99% to non-peat, not other peat. JV (2026-12-22): recall-first labels as a method are dropped (FPR saturates in the SSP3-7.0 core); LOPO interior folds are the fair skill for SSP1-2.6 (Table 3 overall LOPO a floor); thin recall (5-29 test bogs per forest-bin) now drawn in Fig 4B: recall recovers to ~0.6-0.7 at 17-18 C | `output/pl2/threshold_sensitivity*.csv/png` |
| E20 | Flag (JV, for later): consider adjusting the forests' operating point; the application would trade FPR for recall | Not started |

## 8. Decisions and TODO at the end of the 2026-12-22 session

Decisions (JV, 2026-12-22), superseding earlier rows where they conflict:

| # | Decision |
|---|---|
| F1 | Recall-first operating points dropped as a method. Kept only as a robustness check, merged into `pl2_calibrationCheck.R` (cuts down to 0.01, a population using the same cut today and in the future, lost-to class); `pl2_thresholdSensitivity.R` deleted |
| F2 | Fig 4: points plus plain bin means. Per-forest 0.25 C bio10 bin values in one symbol, thin bins (5-29 test bogs) lighter, a line joining the mean over forests per bin; no GAM curve, no band. Keep the scenario bands and the "recall untestable" region above 18.05 C. Main text, limited weight |
| F3 | No skill maps (JV, 2026-12-22, revised): the patterns in Fig 4 are not strong enough to present geographically. A reader looks up a bog's bio10 and reads its likely skill off Fig 4. The reliability rasters keep offset, DI and the area of applicability only. No cold-cell forest is needed. The GAM stays only for the axis comparison |
| F4 | Area of applicability: Tukey fence over all five leave-one-out folds (2.06; resolves E15) |
| F5 | `fig_skill_axes` (supplement): FPR row only |
| F6 | Cumulative arm: supplement only; truncation for beyond the edge (E18) |
| F7 | Manuscript framings and caveats are recorded as a comment block in `ms/ms.qmd` under "Skill against warming beyond the training bogs", plus a note on Discussion (ii) |

TODO, in order (**all done 2026-12-22**; the interior-fold skill now comes from the `lopo_interior_*` study numbers, not the pipeline):
1. `pl2_fitErrorProfiles.R`: per-forest bin means along bio10 for Fig 4 (F2), AOA fence = LOPO (F4); drop `skill_curves`, the GAM curves and the inside-range value (keep the axis-comparison GAMs).
2. `ms/make_figures.R`: Fig 4 (F2), `fig_skill_axes` FPR only (F5), Table 4 by bio10 bin.
3. `pl2_mapReliability.R`: remove the skill layers, the recall band and `inside_range` (F3); keep DI, offset and AOA; drop the skill columns from `reliability_summary.csv` and `reliability_at_lyngstad.csv` and fix their readers (`ms/make_figures.R`, `ms/_setup.R`, `tools/audit_checks.R`).
4. `tools/audit_checks.R`: rewrite I25/I27 for the bin means; L6/I20/I20b unchanged.
5. Rerun `pl2_fitErrorProfiles.R` -> `pl2_mapReliability.R` -> `pl2_compareScenarios.R` -> `ms/make_figures.R` -> audit; record in `notebook.md`.
6. Stage 6 (manuscript): Methods and Results for the new design, Discussion (ii), Fig 4 and S-figure captions, S8 note on the lenient cuts, `_setup.R` keys; claims C5/C6 for JV. Uses the ms.qmd notes (F7).
7. Stage 7: update the memory note on the reliability layer; close the plan.

## 6. Not in scope

The pinned partition axis (bio10), the three classes, the production model and the
projection itself; the slope explanation of the warm partition (JV: Discussion, maybe);
JV's nearest-training-bog offset (D4 c, future work).
