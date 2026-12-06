# Alignment M: the model, partitions/CV arms, skill vs offset, area of applicability (ms.qmd l. 562-608)

Checked against: ms/ms.qmd (frozen commit), R/pl2_*.R, R/functions.R, R/config.R, ms/make_figures.R, output/pipeline_settings.csv and small output CSVs (output/pl2/*). randomForestSRC behaviour checked in the installed package (3.6.2) with `Rscript --vanilla`: `make.size`, `make.wt`, `get.importance`, `get.seed` and the default `samptype`.

Settled up front (the contested point): **the code and the ms now agree. The pairwise arm calibrates the skill curves, and LOPO is the production-skill estimate.** Code: `CV_ARM <- "pairwise"`, `COMPARE_ARM <- "lopo"` (pl2_fitErrorProfiles.R:118-119; registry `cv_arm = pairwise`). The AOA fence also uses pairwise DI (:271-272). Ms: l. 581 (LOPO = production skill), l. 584 and l. 594 (pairwise fits the curves, pairwise is the calibration set), l. 606 (fence on pairwise DI), l. 733 (LOPO quoted). notebook.md 2026-09-14 records the switch from LOPO to pairwise. Only stale code comments still describe LOPO (M10). The memory note "contested" is out of date.

Also settled: **no model can see `dataset`, `x`, `y`, `partition` or `envelope_side`.** VI fits drop scenario/x/y and exclude `dataset` (pl2_weightFeaturesDataPartitioning.R:85-91). CV excludes response/partition/envelope_side/dataset/x/y (pl2_evaluate.R:84-87). The production fit drops x/y (pl2_predict.R:44-46) and excludes `dataset` (:57). **The DI uses dynamic predictors only:** 32 of 43, all of them climate; the 11 static predictors are slope, elevation and the 9 palaeo predictors (pl2_freezeDIRuler.R:81-88; di_ruler_summary.csv `metric variables = 32`; no negative weights). Ms l. 605 is correct.

## Findings

| id | class | sev | ms line(s) | code (file:line) | finding (what the text says vs what the code does, concrete values) | suggested fix (ms / code / both, one line) |
|---|---|---|---|---|---|---|
| M1 | UNSTATED-MATERIAL | I | 583, 597, 779, 1031 | pl2_evaluate.R:361-383; pl2_fitErrorProfiles.R:351-388 | The ms calls the 20 pairwise folds "independently fitted models" and resamples them as 20 clusters. In the code they are only **5 distinct training sets**, each refitted 4 times with different seeds (−1001…−1020), and each test partition is shared by 4 folds. The cluster bootstrap treats the 20 folds as independent, so the intervals capture seed noise plus 5 training sets, not 20. The CIs are likely too narrow. | both: ms says "5 training partitions × 4 test partitions"; code: resample training partitions (5 clusters), or state the dependence |
| M2 | MISMATCH | I | 583, 598 | pl2_fitErrorProfiles.R:413-415; output/pl2/error_profiles_by_bin{,_compare}.csv | The ms says pairwise skill "is lower than the production model's" and that the curves are "a floor on the production model's". The code's own LOPO reference arm contradicts this in several bins. Coldest bin recall_bog: pairwise 0.38, LOPO 0.18. fpr_bog in bins 3-5: pairwise 0.11-0.12, LOPO 0.52-0.63. Pairwise is lower on overall macro AUC only (0.733 vs 0.785, tbl_cv). The header at pl2_fitErrorProfiles.R:31-34 itself says the two arms "disagree on the SHAPE of the curve". | ms: drop "floor"; say the pairwise curve has a different shape from LOPO, not a uniformly lower level |
| M3 | UNSTATED-MATERIAL | I | 603, 606 | pl2_weightFeaturesDataPartitioning.R:132-140; randomForestSRC `get.importance` | The ms says "importance-weighted" but not which importance. The code uses `importance=TRUE`, which is rfsrc **"anti" VIMP on overall OOB misclassification** (default perf.type), "all" column. With make.wt/make.size, bog rows are out of bag in only 1.5% of trees (calibration_oob_trees.csv), so this column is driven by nonpeat/otherpeat errors. It has Spearman ρ 0.95 with the otherpeat-class VI and 0.65 with the bog-class VI (variable_importance_brf.csv). Slope alone is 0.33 of "all" and 0.04 for bog. The DI weights and the inline `static_share` (l. 606) therefore measure what separates peat from non-peat more than what separates raised bog from the rest. | ms (S1 Text): name the VIMP type and column; consider bog-class or `perf.type="gmean"` VI for the ruler (code) |
| M4 | DEFECT | I | 578, 942 (S2 Table) | ms/make_figures.R:1417-1452 | S2 Table (ms/tables/tbl_partitions.csv) reports **`axis_feature = ngd10`** and gives ngd10 ranges in the columns axis_min…axis_bog_max. This is because make_figures still takes the partition axis to be the top-VI material predictor (comment :1417-1419). The pipeline pins bio10 (config.R:45; registry `axis_rule = pinned: bio10`). The bio10 columns in the same table are correct. A reader of S2 sees the wrong axis named. | code: set `PART_AXIS <- "bio10"` (or read the registry `axis_rule`) in make_figures.R |
| M5 | MISMATCH | W | 564 | pl2_predict.R:84-92; randomForestSRC `make.size`, default `samptype="swor"` | Ms: "each of 1,000 trees was grown on a class-balanced **bootstrap** sample". Code: sampling **without replacement** (rfsrc default swor). Each tree gets 3 × n_min = 3 × 1,615 = 4,845 cells (5.9% of 82,365), drawn with probability ∝ 1/class frequency (`make.wt`). Raised bogs are therefore in ~98.5% of trees (l. 620 already says so). | ms: "a class-balanced subsample drawn without replacement (3 × 1,615 cells per tree)" |
| M6 | MISMATCH | W | 604 | pl2_freezeDIRuler.R:81-100; pl2_weightFeaturesDataPartitioning.R:48,54,120-166; pl2_predict.R:31,91 | Ms: "Weights and standardisation were frozen once **from the production fit**". Code: the weights are the median VI over 5 separate 500-tree fits (seeds 1001-1005), not the production fit (1,000 trees, seed −42). The scaling is the mean/SD of the pooled current frame, not a property of any fit. Rankings differ slightly (production: slope, elevation, bio10, bio02; ruler: slope, elevation, bio02, ngd10, …, bio10 7th). | ms: "frozen once from the pooled training frame (median importance over five balanced forests)" |
| M7 | UNSTATED-MATERIAL | W | 566 | rfsrc defaults (randomForestSRC 3.6.2) | "Default values" are, for this frame: mtry = ceil(√43) = 7, nodesize = 1, splitrule gini and **nsplit = 10**. nsplit = 10 means randomised split points rather than exhaustive CART splits. These depend on the package version. | ms S1 Text: give the version and these values |
| M8 | MISMATCH | W | 576 | output/pl2/modeling_frame_regional.csv | Ms: the projection "moves **every** Norwegian bog into a climate warmer than any Norwegian training bog". Computed: 98.4% of the 1,116 Norwegian bog cells have SSP3-7.0 bio10 > the Norwegian bog maximum (16.45 °C). Only 12% exceed the pooled training-bog maximum (19.41 °C). | ms: "almost every (98%)" |
| M9 | TEXT-ONLY | W | 586 | pl2_evaluate.R:246-258; ms/make_figures.R tbl_cv | Ms: skill was "summarised **per fold** by … for raised bog … its one-vs-rest AUC". Per-class AUC is computed but not saved per fold (`slice_metrics` keeps only summary, recall_*, fpr_*). tbl_cv and @tbl-cv have no bog AUC. Bog AUC exists only per offset bin (error_profiles_*). | ms: move bog AUC to the per-bin sentence (or code: save auc_* per fold) |
| M10 | DEFECT | W | — | pl2_evaluate.R:3, 127-131; pl2_fitErrorProfiles.R:305-306; functions.R:416-417, 682-683; pl2_freezeDIRuler.R:70-71; pl2_predict.R:3 | Several comments do not match the code. evaluate PURPOSE says "pairwise CV" only, but the code runs two arms. evaluate:127-131 says LOPO's DI axis is the one that lines up with the map, from the time LOPO calibrated. fitErrorProfiles:305 says bins are "usually 1 or 2" models; pairwise has 4-6. functions.R:416 says the "normalisation constant stays per-fold", but it is frozen. functions.R:682-683 and freezeDIRuler:70 say gap rows are dropped; the partitions tile the axis completely. predict:3 says the script "writes the frozen DI ruler". | code: update the comments |
| M11 | DEFECT | W | — | pl2_freezeDIRuler.R:175-219 | The weight-mass diagnostic (`ruler_weight_mass.csv/png`, `ruler_importance_vs_shift.png`) is not filtered to the rfsrc method. It sums rfsrc VI, randomForest MDA and glmnet |coef| together. It is not used by the ms: `static_share` (ms l. 288 of the setup chunk) filters correctly. | code: filter `method == "Balanced Random Forest"` |

## Answers to the methods reader's questions

- **Q2 (balancing):** `rfsrc(case.wt = make.wt(y), sampsize = make.size(y))`, with default samptype "swor" (pl2_predict.R:84-92; pl2_evaluate.R:186-194). `make.size` = min class count × n classes = 4,845 rows per tree, drawn without replacement. `make.wt` gives case weights ∝ 1/class frequency. A bog row is out of bag in 1.5% of trees (≈15 of 1,000; output/pl2/calibration_oob_trees.csv). Ms should say it: **yes** (M5).
- **Q3 (defaults):** mtry and nodesize are not set (rfsrc defaults). randomForestSRC 3.6.2 gives mtry 7, nodesize 1, nsplit 10 and splitrule gini. **S1 Text** (M7).
- **Q13 (DI):** Importance is rfsrc "anti" VIMP, overall ("all") column, median of 5 × 500-tree fits (pl2_weightFeaturesDataPartitioning.R:120-166; pl2_freezeDIRuler.R:81-88). Negative weights are set to 0 (functions.R:501); none occur. Standardisation is the mean/SD of the pooled current frame (functions.R:419-425). The normaliser is the mean distance from 2,000 random anchor rows (seed 42) to all 82,365 training rows (functions.R:512-555), = 0.07293. In CV the nearest neighbour is the **fold's** training rows, but scaling and normaliser stay those of the **full** frame (pl2_evaluate.R:159-172). The Tukey fence is pooled over all held-out rows of the 20 pairwise folds, all classes (329,460 rows; pl2_fitErrorProfiles.R:271-272) = 1.976. **S1 Text** (importance type: yes, M3).
- **Q14 (binning):** Edges are quantiles (0, 1/8, …, 1) of the offset among held-out bog rows pooled over the 20 pairs, so each bog counts 4 times (6,460 rows; bins hold 761-854). Outer bins are open (−Inf/+Inf), intervals right-closed (pl2_fitErrorProfiles.R:322-332). Per-bin metrics: macro AUC, macro G-mean, and per class recall/fpr/AUC. CIs are 2.5/97.5 percentiles over 500 fold resamples (:351-388). No smoother: the "curve" is the binned estimates, and the map interpolates between bin medians. Ms "fitted" (l. 584) means binned. **S1 Text**.
- **Q15 (pairwise fits):** 20 separate rfsrc fits, one per ordered (train, test) pair. Each training partition is refitted 4 times with seeds −(1000+i). All use 1,000 trees and the same balanced recipe (pl2_evaluate.R:361-383, 186-194). **Yes** (it bears on the bootstrap, M1).
- **Q24 (partitions):** n_bog = 1,615 = 5 × 323, so no remainder (the code gives any remainder to the first groups, functions.R:737-747). Bogs are sorted by `order()`, which keeps row order on ties. A bog keeps its sorted group even if a tie puts it across a cut. Non-bogs are assigned with `findInterval` on the midpoint cuts, left-closed: a value equal to a cut goes up (functions.R:776-804). The cut values are not saved (only bog min/max per group). **No**.
- **Q30 (fold summaries):** tbl_cv is the unweighted **mean over folds** of the per-fold metrics (ms/make_figures.R:1505-1527). G-mean = geometric mean of the three per-class recalls, 0 if any recall is 0 (functions.R:648-653). AUC is one-vs-rest Mann-Whitney with average ranks for ties (functions.R:659-678). Macro AUC = mean of the 3 OvR AUCs. **S1 Text** (the "means over folds" is already in the @tbl-cv caption).
- **Q33 (seeds; all R/*.R in RUNALL):**
  - pl0_labelNorwayBlock.R:50-51 `set.seed(42)` (stratified absence draw, functions.R:929)
  - pl0_sampleEUabsences.R:34-35 `set.seed(42)`
  - pl2_createModelingFrame.R:64-65 `set.seed(42)` (future `spatSample` of 200,000 cells)
  - pl2_weightFeaturesDataPartitioning.R:129/180/228 `set.seed(1000+rep)` (rfsrc ×5, randomForest ×3, cv.glmnet ×3)
  - pl2_freezeDIRuler.R:54 seed 42 → functions.R:517 (2,000-anchor subsample)
  - pl2_exploreClimateHistory.R:84 `set.seed(20261006)` (GCM-cell bootstrap)
  - pl2_partitionDataByTopFeature.R:35 seed 42 (set but unused)
  - pl2_evaluate.R:381 rfsrc seed −(1000+i), i = 1..20; :397 −(2000+p), p = 1..5
  - pl2_predict.R:91 rfsrc seed −42
  - pl2_fitErrorProfiles.R:134/355 `set.seed(42)`, reset before each bootstrapped profile
  - pl2_persistenceSeparation.R:154 `set.seed(1)` (label permutation), :193 rfsrc seed −1
  - pl2_calibrationCheck.R:76 `REF_SEED = −4242` (reference forest), −4243 (diagnostic forest)
  
  Ms: **S1 Text** (a single line "all random steps are seeded; seeds in the code" suffices).

## Parameters

```csv
parameter,ms_line,ms_value,code_value,code_location,registry_script,registry_setting,registry_value,status
learner package,564,randomForestSRC,randomForestSRC rfsrc(),pl2_predict.R:84,,,,not_in_registry
production trees,564,1000,1000,pl2_predict.R:31,R/pl2_predict.R,ntree,1000,match
CV trees (same learner),580,same learner,1000,pl2_evaluate.R:41,R/pl2_evaluate.R,ntree,1000,match
class balancing,564,class-balanced bootstrap sample,make.wt + make.size; swor subsample of 3 x n_min,pl2_predict.R:88-89,,,,mismatch
bog share of frame,564,inline,1615/82365,ms setup fr()/n_all,,,,ms_inline
class rule,565,argmax,max.col ties first,pl2_evaluate.R:216; pl2_predict.R:115-118,,,,not_in_registry
mtry / nodesize,566,package defaults,defaults (7 / 1; nsplit 10),pl2_predict.R:84-92,,,,not_in_registry
dataset as predictor,567,never,excluded,pl2_predict.R:57; pl2_evaluate.R:84-87,,,,not_in_registry
partition axis,577,bio10,bio10 (pinned),config.R:45; pl2_partitionDataByTopFeature.R,R/pl2_partitionDataByTopFeature.R,axis_rule,pinned: bio10,match
number of partitions,578,5,5,pl2_partitionDataByTopFeature.R:25,R/pl2_partitionDataByTopFeature.R,k_partitions,5,match
bogs per partition,578,inline,323,functions.R:737-747,,,,ms_inline
cut rule,578,midway between adjacent bog groups; ends open,midpoint cuts; -Inf/Inf,functions.R:776-790,,,,not_in_registry
LOPO folds,581,5,5,pl2_evaluate.R:390-399,R/pl2_evaluate.R,arms,pairwise;lopo,match
pairwise pairs,582,20,20 (20 separate fits on 5 training sets),pl2_evaluate.R:361-383,R/pl2_evaluate.R,arms,pairwise;lopo,match
calibrating arm,584,pairwise,pairwise,pl2_fitErrorProfiles.R:118,R/pl2_fitErrorProfiles.R,cv_arm,pairwise,match
production-skill arm,581,LOPO,lopo (compare arm),pl2_fitErrorProfiles.R:119,R/pl2_fitErrorProfiles.R,compare_arm,lopo,match
per-fold metrics,586,macro AUC; bog recall; bog FPR; bog OvR AUC,macro AUC; recall_*; fpr_* (per-class AUC not saved per fold),pl2_evaluate.R:246-258,,,,mismatch
offset reference,592,median bio10 of training-fold bogs,median bio10 of bog rows in training partitions (NO+EU),pl2_fitErrorProfiles.R:226-235,R/pl2_fitErrorProfiles.R,profile_axis,offset,match
number of bins,596,8,8,pl2_fitErrorProfiles.R:131,R/pl2_fitErrorProfiles.R,n_bins,8,match
bog rows per bin,596,about 800,761-854 (6460/8),output/pl2/error_profiles_by_bin.csv,,,,match
bootstrap unit,597,20 folds,folds of pairwise arm (20),pl2_fitErrorProfiles.R:357-360,,,,match
bootstrap resamples,597,500,500,pl2_fitErrorProfiles.R:133,R/pl2_fitErrorProfiles.R,n_boot,500,match
DI distance,603,Euclidean NN / mean training distance,weighted Euclidean NN (k=1) / mean anchor-to-all distance,functions.R:440-581,R/pl2_freezeDIRuler.R,norm_sample,2000,match
DI frozen from,604,production fit,median VI of 5x500-tree fits; pooled-frame scaling,pl2_freezeDIRuler.R:81-100,R/pl2_freezeDIRuler.R,weights_method,Balanced Random Forest,mismatch
DI predictors,605,32 climate predictors,32 dynamic (all climate),pl2_freezeDIRuler.R:81-88; di_ruler_summary.csv,R/pl2_freezeDIRuler.R,metric_predictors,projection-dynamic only,match
static importance share,606,inline,sum static median VI / total (rfsrc),ms setup static_share,,,,ms_inline
AOA threshold rule,606,Tukey upper fence of pairwise held-out DI,Q75+1.5 IQR of pairwise held-out DI (1.976),pl2_fitErrorProfiles.R:271-272,R/pl2_fitErrorProfiles.R,aoa_rule,Tukey upper fence of held-out DI,match
skill axis for map,607,signed temperature offset,offset on bio10,pl2_fitErrorProfiles.R:122,R/pl2_fitErrorProfiles.R,axis_feature,bio10,match
```

## Rejected defect claims

- **B4 #2, "AOA mask too permissive because the fence is on pairwise DI while map DI is to the full frame":** the design is as the ms states (l. 606), and the effect is small. A LOPO-based fence would be 1.867 against the pairwise 1.976 (computed from predictions_cv_topfeature.csv). Future DI q99 is 1.44, and 0.21% of future cells exceed the current fence. Not consequential.
- **B4 #7, "rfsrc reproducibility in VI reps relies on R's RNG":** with `seed = NULL`, rfsrc's `get.seed` draws `runif(1, 1, 1e6)` from R's RNG, so `set.seed(1000+rep)` makes the fits reproducible. Not a defect.
- **B4 #6, unused partition seed:** true (functions.R:700-702, nothing random follows), but harmless. The registry seed only misleads.
- **B4 #3, #4, #5 (stale comments):** confirmed; folded into M10 (W).
- **B4 #8 (ruler not from the production fit):** confirmed; reported as M6 (ms wording).
- **B4 #14 (per-class AUC not saved):** confirmed; reported as M9 because the ms claims it.
- **B4 #1 (weight-mass diagnostic mixes methods):** confirmed, but the ms computes its own correctly filtered share; kept as M11 (W).
- **B4 #20 (empty partition × class only warned):** moot for this run. Every partition has all three classes (tbl_partitions.csv: ≥323 bog, ≥805 otherpeat, ≥602 nonpeat).
