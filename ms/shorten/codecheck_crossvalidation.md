# Code check: cross-validation, skill along the gradient, area of applicability

Decisions made by Claude on JV's instruction (2026-12-22: document, no step-by-step
approval). To undo one, revert its commit or restore the lines from git.
Text checked: Methods "Evaluating transfer into a warmer climate" (three subsections); Results
"Cross-validated skill", "Skill along the temperature gradient", "Reliability of the projection
where it is read"; S1 Text *Random forest settings* and *Dissimilarity index*; S2, S3 and S5
Table; S3 Fig. Code checked: `R/pl2_weightFeaturesDataPartitioning.R`,
`R/pl2_partitionDataByTopFeature.R`, `R/pl2_freezeDIRuler.R`, `R/pl2_evaluate.R`,
`R/pl2_fitErrorProfiles.R`, `ms/make_figures.R`, `ms/_setup.R`, `tools/audit_checks.R`.

## Decisions

| # | Where | What | Done | Reason |
|---|---|---|---|---|
| C1 | evaluate | Fold composition, confusion matrices, DI summaries per fold | deleted | only `tbl_confusion_lopo` read one of them, and nothing read that |
| C2 | evaluate | "Does the cross-validation reach the projection's DI?" (table and figure) | deleted | not reported; the manuscript reads skill on bio10, and DI only as a mask |
| C3 | fitErrorProfiles | Skill in bins of the offset (both references, four arms) and of DI, class-conditional score quantiles, three figures | deleted | superseded by the bio10 bins (your decisions F2 and F3) |
| C4 | fitErrorProfiles | Run-time composition check; pooled numbers "for the record" | deleted | they described the offset bins; see open point 3 |
| C5 | fitErrorProfiles | False-positive rate by absence class and data block | kept, tagged, now in the bio10 bins | you asked for it to be written out until found necessary (E3) |
| C6 | fitErrorProfiles, make_figures, audit check I25 | Pairwise arm in the bio10 bins | deleted | S5 Table shows only the cumulative arm; S3 Table still has the pairwise arm |
| C7 | fitErrorProfiles | Axis comparison for recall; AICs | kept, tagged | see open point 2 |
| C8 | freezeDIRuler | Two diagnostic figures | deleted | not reported; the weight table stays (audit digest) |
| C9 | weightFeatures | Cross-checks with randomForest and glmnet, per-class importances, stability figure | kept, tagged | evidence that the weights are stable; the script takes 66 min to rerun |
| C10 | supplement, S1 Text and S1 Table note | "Permutation importance ... values are shuffled" | text corrected to "anti" importance | `importance = TRUE` in randomForestSRC 3.x; see open point 1 |
| C11 | make_figures | About 70 numbers the text never uses | deleted | not reported |
| C12 | all five scripts | Headers | rewritten | rule 2 |

The text matches the code on: the partitions, the arms and their forests, the cutoffs, the
bins and entry rules, skill per forest and then the mean, the three axes and the additive
models, the 32 climate predictors in the index, and the outlier fence over all five folds.

## Open points for JV

1. **The importance is "anti", not permutation, importance.** randomForestSRC's manual says it
   "may be less accurate in settings such as highly imbalanced classification". It sets the
   weights of the dissimilarity index and the ranking in S1 Table. The pipeline's own check, a
   true permutation importance from the randomForest package, ranks the predictors much the
   same (Spearman 0.87 over all 43, 0.81 over the 32 in the index). Changing it would mean
   rerunning the 66 min script and everything after it, so I only corrected the wording.
2. **S3 Fig's comparison holds for false positives only.** For recall over all four arms, the
   dissimilarity index fitted best (deviance explained 0.302, against 0.294 for bio10 and 0.293
   for the offset). The text says "false-positive rates" and is correct; the Discussion note
   "skill followed the temperature gradient more than similarity" is broader than that.
3. **One safeguard of the skill revision is gone** (C4, the 20-point warning). The others remain:
   skill functions that refuse rows from several forests, the regression test (audit I24), and
   the independent re-derivations (audit I25, I26).
4. **The mean distance between training cells is estimated from 2,000 sampled cells**, not
   computed over all pairs. S1 Text does not say so.
