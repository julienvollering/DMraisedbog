# Open points for the Discussion, the reviewers and the submission

Collected on 2026-12-30 from the plans, decision tables, code checks and spec diff before they were
deleted. Only what was still open is here; delete a point once it is dealt with.
The full context is in git (see *Deliverables* in `CLAUDE.md` for how to read a deleted file); the
source file is named in brackets. The Discussion notes in `ms.qmd` hold the main argument and are not
repeated here.

## To do before submission

- [ ] Rerun the spec diff (blind readers compare the Methods with the code) on the final text, instead
      of trusting the one of 2026-12-07. How to run it, and the prompts: `review/specdiff/README.md`,
      `review/specdiff/prompts/` [plan_qualityControl.md, B6].
- [ ] Citation still missing: Natura 2000 version 2021 rev. 1 (`TODO cite` in `ms.qmd`).
- [ ] Archive a release (Zenodo) and cite it; fill in *Data availability* [ledger_software.md].
- [ ] `tbl-software`: patchwork, foreign and httr2 are used but not listed. The comment under the table
      still gives the rerun of 2026-12-09 as the source of the versions [codecheck_projection.md].
- [ ] S1 Text, counts typed by hand (e.g. "21 of 1,137") have no guard and will not follow a rerun of
      `pl0_labelNorwayBlock.R` [codecheck_trainingdata.md].

## Not said in the text (JV to decide)

- 168 of the 614 climate-history pixels lie below 150 m, where the ground may have risen from the sea
  after deglaciation, so their past may start too early [codecheck_climatehistory.md].
- The mean distance between training cells, which scales the dissimilarity index, is estimated from
  2,000 sampled cells, not from all pairs [codecheck_crossvalidation.md].
- Discussion note "skill followed the temperature gradient more than similarity" holds for false
  positives only. For recall over all four arms the dissimilarity index fitted best (deviance explained
  0.302, bio10 0.294, offset 0.293) [codecheck_crossvalidation.md].
- The comment above the cross-validation in `R/pl2_evaluate.R` still says that leave-one-partition-out
  trains on nearly as many rows as the production model. Without partition 1 it is 28% (notebook
  2026-12-28).

## For the Discussion

- **Size of the averaging bias.** How far can a 30-year mean rise above a centennial or millennial mean?
  Neither record resolves it. A bound: under SSP3-7.0 the future summer exceeds the warmest slice of a
  pixel's own past by a median of about 3.5 °C (TraCE21k) or 3.2 °C (EPOCH-2), under SSP1-2.6 by about
  1 °C, where the bias could matter. JV: what we need is how far 30-year averages depart from millennial
  means [ledger_climatehistory.md].
- **Norwegian other peatland is mostly called raised bog** in cross-validation. The S3 Table note gives
  only the slope explanation [ledger_cvskill.md, point 5].
- **Distance to the nearest training raised bog** as an alternative to the offset. JV: future work
  [ledger_cvarms.md; plan_skillRevision.md, D4].
- **The operating point of the RFs.** JV: an application could trade false positives for recall
  [plan_skillRevision.md, E20].
- **Three lines of evidence**, the table of what each one answers, its blind spot and what covers it.
  The notes in `ms.qmd` cite it [plan_climateHistory.md, 8.1].

## Questions a reviewer may ask

*Training data* [ledger_europe.md, ledger_trainingblock.md, ledger_labels.md]
- Why 1 km^2^ for small sites, and how much other land do they bring in? How precise are the plot positions?
- Does the plot requirement bias which large sites are kept, in space and at the warm end?
- Why would habitat 7110 catch other mires when blanket bog has its own code?
- Are the labels comparable between blocks (AR50 against a compilation of national maps, a complete
  inventory against protected sites)? Could the model learn block differences that line up with climate?
- Can raised bogs outside Natura 2000 enter as other peatland?
- Region IV cuts off the cold, wet flank in Europe. The land-use screen removes drained lowland bogs.
- Why 25 absences per raised-bog cell, and strata on bio10 only? Does leaving out mixed cells make the
  classes look easier to separate?
- Does oversampling warm absences lower the raised-bog score at the warm end (Discussion vii)?

*Model-free lines* [ledger_modelfree.md, ledger_climatehistory.md]
- Why these band edges, and why no intervals on the prevalences?
- Does the selection of European presences vary with temperature? How does Europe's trend carry to Norway?
- Why growing-season precipitation and not a water balance?
- Why is past precipitation not corrected for observed change? How do 1° EPOCH-2 anomalies reach
  30-arc-second pixels? Why one starting time for all pixels?

*Model, skill and projection* [ledger_cvarms.md, ledger_aoa.md, ledger_predictors.md, ledger_projchange.md]
- Is leave-one-partition-out skill pessimistic as an estimate for the production model? JV: slightly at
  most, and would probably not argue it.
- The importance is randomForestSRC's "anti" importance. A true permutation importance ranks the
  predictors much the same (Spearman 0.87 over all 43, 0.81 over the 32 in the index).
- One climate model leaves out the spread between models.
- Why are 20 mapped polygons not predicted raised bog today? Is the polygon mean sensitive to size?
- What does non-peat mean for an existing peat body (Discussion iii)?
- Prevalence-corrected probabilities were removed from the pipeline. To restore them:
  `git show e896344:R/pl2_calibrationCheck.R` [codecheck_projection.md].
