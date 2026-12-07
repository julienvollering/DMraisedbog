# Code spec B4 — pipeline-2 slice (modelling frame → reliability maps)

Scope: `pl2_createModelingFrame.R`, `pl2_weightFeaturesDataPartitioning.R`, `pl2_freezeDIRuler.R`, `pl2_partitionDataByTopFeature.R`, `pl2_evaluate.R`, `pl2_predict.R`, `pl2_fitErrorProfiles.R`, `pl2_mapReliability.R`, with helpers in `functions.R` and constants in `config.R` (the scripts `source("R/functions.R")` / `source("R/config.R")`).

Conventions used below:
- "current" = CHELSA 1981-2010; "future" = CHELSA 2071-2100, GCM `GFDL-ESM4`, primary scenario `ssp370`; extra scenario `ssp126` (config.R:21-22, 29-30). Everything is projected only; no model is fitted on future climate.
- Norway grid = 250 m, EPSG:3035 (from file names `..._250m_Norway_..._EPSG3035.tif`, pl2_createModelingFrame.R:83-84) {inferred from file name}.
- The response has three classes in this order: `RESPONSE_LEVELS = c("nonpeat","otherpeat","bog")` (config.R:37).
- Every script also calls `record_settings()` (config.R:80-102). It replaces that script's rows in `output/pipeline_settings.csv` with the named settings. This is bookkeeping only; nothing downstream in this slice reads it.

---

## Processing steps

### B4-01 Norway scenario stacks: drop label layer, write projection stacks
- section / script: pl2_createModelingFrame.R:62-113
- inputs: `output/predictors_regional_250m_Norway_current_EPSG3035.tif`, `..._future_EPSG3035.tif` (ssp370), `..._future_ssp126_EPSG3035.tif`. All are 250 m, EPSG:3035, Norway only.
- operation: Reads the current and future predictor stacks and removes every layer whose name contains "artype" (the Norway label source). The current layer names become the predictor list `feat`. The script writes the current and primary-future stacks unchanged, and writes the ssp126 stack subset/reordered to the current layer names.
- outputs: `output/pl2/scenario_current.tif`, `output/pl2/scenario_future.tif`, `output/pl2/scenario_future_ssp126.tif`. These are the projection rasters used by B4-40 and B4-53, and by B4-27 as a template. `feat` is passed on as the predictor set.
- parameters:
  - `seed = 42` {stated} (pl2_createModelingFrame.R:64-65)
  - `layer exclusion pattern = "artype"` {stated} (:87-88)
  - `gdal options = COMPRESS=LZW, TILED=YES` {stated} (:93)
  - `extra scenarios = setdiff(FUTURE_SCENARIOS, FUTURE_SCENARIO) = "ssp126"` {inferred from config.R:21,29-30}
  - `file suffix = "_ssp126"` {inferred from scenario_suffix(), config.R:33}
- choices: The predictor set is defined by the current stack's layer names minus "artype" layers {stated}. The number of predictors is not fixed in code; comments say 43 {guessed from comment :17}.
- randomness: none (set.seed is called here but consumed in B4-10)

### B4-02 Norway block: extract predictors at block coordinates
- section / script: pl2_createModelingFrame.R:117-124
- inputs: `output/pl0/no_block_coords.csv` (columns x, y, response, dataset; EPSG:3035 assumed) and the current stack from B4-01.
- operation: Extracts current predictor values at each (x, y) with `terra::extract` (default method, i.e. the value of the cell containing the point) and binds on x, y, response and dataset. Any row with an NA in any column is dropped (`drop_na()`).
- outputs: `df_no`, the complete-case Norway rows.
- parameters: none
- choices: Incomplete rows are dropped. The count is only printed (:124) {stated}. Threshold-variable NA→0 filling for Norway is not done here; per the comments it happened upstream on the raster {guessed from comment :51-53}.
- randomness: none

### B4-03 EU presences: one point per polygon, deduplicated per 250 m cell
- section / script: pl2_createModelingFrame.R:131-147
- inputs: `data/DMraisedbog.gpkg`, layer `Presences_EU`, and the 250 m grid `output/pl0/epm_map_cat_250m.tif`.
- operation: For each geometry, takes `st_point_on_surface()` coordinates as x, y and labels it response="bog", dataset="EU". Computes the 250 m cell index for each point and drops points that fall outside the grid (`filter(!is.na(cell))`). Keeps the first row per cell (`distinct(cell)`).
- outputs: `eu_presence` (x, y, response, dataset).
- parameters:
  - `dedup unit = one 250 m cell of epm_map_cat_250m.tif` {stated :142-146}
- choices: Uses point-on-surface rather than the centroid {stated}. There is no CRS transform: the layer's coordinates are used directly as grid coordinates {stated (absence of transform)}. Out-of-grid points are dropped without a count.
- randomness: none

### B4-04 EU presence land-use / water screen
- section / script: pl2_createModelingFrame.R:154-156; functions.R:251-296
- inputs: `eu_presence` and `output/pl0/landuse_screen_250m.tif`. The screen raster has 4 bands, named in code as cropland, builtup, water and nodata (percent cover; built from ESA WorldCover 10 m per the comment).
- operation: Extracts the 4 bands at each presence point, then computes human = cropland + builtup and nonland = water + nodata. A point is kept only if both are non-NA, human ≤ 50 and nonland ≤ 50. Kept/dropped counts are printed.
- outputs: the screened `eu_presence`.
- parameters:
  - `LANDUSE_MAX_HUMAN_PCT = 50 [%]` {stated functions.R:256}
  - `LANDUSE_MAX_NONLAND_PCT = 50 [%]` {stated functions.R:257}
  - `screen path = output/pl0/landuse_screen_250m.tif` {stated functions.R:251}
- choices: Cells with no screen value are dropped, not kept {stated functions.R:281}. The thresholds are inclusive (≤) {stated}. Norway presences and EU absences are not screened here (they are said to be screened upstream) {guessed from comment :149-153}.
- randomness: none

### B4-05 EU block assembly (presences + absences)
- section / script: pl2_createModelingFrame.R:158-167
- inputs: `output/pl0/eu_absence_coords.csv` (x, y, response, dataset; classes otherpeat/nonpeat per the comment).
- operation: Row-binds the screened EU presences and the EU absences into `eu_block`.
- outputs: `eu_block`.
- parameters: none (the printed text hard-codes "from 701 geometries", :164)
- choices: The absences are used as provided upstream {stated}.
- randomness: none

### B4-06 EU predictors: bilinear sampling of native CHELSA + paleo, plus EU terrain
- section / script: pl2_createModelingFrame.R:173-178; functions.R:182-223, 34-68, 86-107
- inputs: `eu_block` coordinates (EPSG:3035); `grid_250m` (`output/pl0/epm_map_cat_250m.tif`); native CHELSA current stack `data/CHELSA/1981-2010/CHELSA_*.tif` (30 arcsec, EPSG:4326, 1981-2010); paleo stack `data/CHELSA/paleo_derived/paleo_*.tif`, excluding files containing "n_consecutive"; `output/pl0/eu_terrain_250m.tif`.
- operation:
  1. Snaps each EU point to the centre of its 250 m cell (stops if any point is outside the grid) and reprojects the centres to EPSG:4326.
  2. Crops the native CHELSA and paleo stacks to the point extent + 0.05° and sets gsp values in [1e5, Inf] to NA (`mask_sentinels`). It then stops if any CHELSA layer's maximum exceeds 1e5 (`assert_plausible`).
  3. Extracts every climate and paleo layer with `method="bilinear"`. It also extracts with `method="simple"` and prints, per layer, how many values were NA under bilinear but present under simple.
  4. Extracts terrain from `eu_terrain_250m.tif` at the original (unsnapped) coordinates, using the default nearest-cell method, and column-binds it.
- outputs: `eu_predictors` (climate + paleo + terrain columns, one row per `eu_block` row).
- parameters:
  - `SENTINEL_VARS = "gsp"`, `MAX_PLAUSIBLE[gsp] = 1e5 [mm]` {stated config.R:70-71}; the classify interval is [1e5, Inf) → NA {stated functions.R:88}
  - `assert_plausible bound = 1e5` {stated functions.R:95}
  - `crop pad = 0.05 [degrees]` {stated functions.R:199}
  - `extraction method = bilinear` {stated functions.R:207}
  - `CHELSA layer name = text between "CHELSA_" and "_1981"` {stated functions.R:39}
  - `paleo layer name = file basename minus "_EUextent_EPSG4326.tif"` {stated functions.R:66}
- choices: Bilinear sampling at the 250 m cell centre is used for climate and paleo {stated}. Terrain is not snapped and uses nearest-cell {stated}. Bilinear NA losses are counted but not prevented {stated}. Paleo layers are not range-checked {stated (only `climate` is passed to assert_plausible)}.
- randomness: none

### B4-07 EU threshold-variable NA → 0
- section / script: pl2_createModelingFrame.R:179; functions.R:140-156
- inputs: `eu_predictors` (predictor columns only).
- operation: For each of gdd5, gdd10, gst, swe and gsp present in the frame, sets NA to 0 in rows where every non-threshold predictor column is non-NA. The number of changed rows is printed per variable.
- outputs: `eu_predictors` with filled threshold variables.
- parameters:
  - `THRESHOLD_VARS = c("gdd5","gdd10","gst","swe","gsp")` {stated config.R:61}
- choices: The fill condition is "all *other* (non-threshold) predictors are non-NA". A row where two threshold variables are both NA still gets both filled {stated functions.R:145-152}.
- randomness: none

### B4-08 EU predictor-set guard and complete-case filter
- section / script: pl2_createModelingFrame.R:181-202
- inputs: `eu_block` and `eu_predictors`.
- operation: Binds x, y, response and dataset to the predictors. Stops if the EU columns are not exactly `feat` (none missing, none extra). Selects `x, y, response, dataset, feat` in that order and drops rows with any NA.
- outputs: `df_eu`.
- parameters: none
- choices: Incomplete EU rows are dropped; the count is only printed (:202) {stated}.
- randomness: none

### B4-09 Pooled current frame
- section / script: pl2_createModelingFrame.R:206-227
- inputs: `df_no` and `df_eu`.
- operation: Row-binds Norway and EU. `response` becomes a factor with levels nonpeat/otherpeat/bog and `dataset` a factor with levels NO/EU. Columns are ordered `response, dataset, feat, x, y`. The script asserts: no NA response; the NO and EU row counts equal those of `df_no` and `df_eu`; no duplicated (x, y, dataset, response).
- outputs: `current`.
- parameters:
  - `response levels = nonpeat, otherpeat, bog` {stated config.R:37}
  - `dataset levels = NO, EU` {stated :211}
- choices: The (x, y) key alone is not unique across blocks; `dataset` is part of the key {stated :217-224}.
- randomness: none

### B4-10 Future frame (block coordinates + random domain sample)
- section / script: pl2_createModelingFrame.R:234-271
- inputs: the primary future stack `preds_fut` (ssp370, 2071-2100, 250 m EPSG:3035) and `no_block` coordinates.
- operation:
  1. Extracts future predictors (with cell xy) at every Norway-block coordinate.
  2. Draws 200,000 random non-NA cells from layer 1 of the future stack (`spatSample`, method random, na.rm=TRUE) and extracts the full stack there.
  3. Binds both sets, removes duplicate (x, y), drops rows with any NA, and sets response = NA and dataset = "NO".
  4. Asserts that every Norwegian current bog cell has a future row with the same (x, y).
- outputs: `future` (response NA, dataset NO, `feat`, x, y).
- parameters:
  - `n_future_sample = 200000 [cells]` {stated :71}
  - `sampling layer = preds_fut[[1]]` {stated :242}
- choices: The extra future rows come from simple random sampling over the Norway domain {stated}. Block coordinates are always included {stated}. Rows with NA in any future predictor are dropped; only bog-cell coverage is checked {stated}.
- randomness: `spatSample(method="random")` after `set.seed(42)` (:65). Whether terra draws from R's RNG is not set explicitly {inferred}.

### B4-11 Combine and write the modelling frame
- section / script: pl2_createModelingFrame.R:275-285, 343-348
- inputs: `current` and `future`.
- operation: Row-binds the two with an id column `scenario` (factor: current, future). Writes the row counts by scenario × dataset × response, then the full frame.
- outputs: `output/pl2/modeling_frame_regional.csv` (columns scenario, response, dataset, feat…, x, y), which is read by B4-13, B4-20, B4-25, B4-38 and B4-50; and `output/pl2/modeling_frame_summary.csv`.
- parameters: none
- choices: The future rows sit in the same file as the training rows, distinguished by `scenario` {stated}.
- randomness: none

### B4-12 Predictor-range table and block-overlap check {diagnostic}
- section / script: pl2_createModelingFrame.R:295-341
- inputs: `mf`.
- operation: For each scenario × dataset and each predictor, computes n, min, q01, median, q99 and max, and writes them in long/wide form. It then warns if, for any predictor, the NO and EU current ranges are disjoint.
- outputs: `output/pl2/modeling_frame_predictor_ranges.csv` (not read by later scripts in this slice).
- parameters: `quantiles = 0.01, 0.99` {stated :302-303}
- choices: none
- randomness: none

### B4-13 Load the training frame for feature weighting
- section / script: pl2_weightFeaturesDataPartitioning.R:81-112
- inputs: `output/pl2/modeling_frame_regional.csv`.
- operation: Keeps the current rows and drops scenario, x and y. `response` becomes a factor in RESPONSE_LEVELS order. The script asserts no NA in response or dataset. Predictors = all columns except response and dataset. Rows with any NA predictor are dropped, with a printed count.
- outputs: `mf_current` and `predictor_names`.
- parameters: none
- choices: `dataset` is excluded from the predictors {stated :91}.
- randomness: none

### B4-14 Production-learner variable importance (balanced 3-class rfsrc, 5 seeds)
- section / script: pl2_weightFeaturesDataPartitioning.R:120-166, 267-278
- inputs: `mf_current` (all current rows, NO + EU, 3 classes) and all predictors.
- operation: Fits `rfsrc(outcome ~ ., ntree=500, case.wt=make.wt(y), sampsize=make.size(y), importance=TRUE)` five times, calling `set.seed(1000+rep)` before each fit. For each fit it keeps `rf$importance` (columns "all" plus one per class). The per-feature summary is the median and SD of the "all" column across the 5 reps.
- outputs: `importance_brf_rfsrc` (per rep, per class) and `weights_brf_rfsrc` (feature, median, sd).
- parameters:
  - `NTREE = 500` {stated :48}
  - `N_REPS = 5` {stated :54}
  - `per-rep seed = 1000 + rep (1001..1005)` {stated :129}
  - `case.wt = randomForestSRC:::make.wt(y)`, `sampsize = randomForestSRC:::make.size(y)` {stated :123-124}. The comments describe a per-tree sample of n_classes × n_rarest drawn with class-equalising probabilities {guessed from comment :117-119}.
  - mtry, nodesize, VIMP type: package defaults, not set in code {guessed}
- choices: The model is fitted on the whole pooled frame with no absence subsampling {stated}. The summary statistic is the median across seeds {stated}. Importance comes from rfsrc's `importance=TRUE` (the comments call it permutation VI) {guessed}.
- randomness: `set.seed(1000+rep)`; no `seed=` argument is passed to rfsrc, so its RNG seed is derived from R's RNG state {inferred}.

### B4-15 Cross-check importance: randomForest balanced forest {diagnostic}
- section / script: pl2_weightFeaturesDataPartitioning.R:170-204, 282-289
- inputs: `mf_current`.
- operation: Fits `randomForest(ntree=500, sampsize = n_min per class, replace=TRUE, importance=TRUE)` three times with `set.seed(1000+rep)`. It takes `rf$importance[, "MeanDecreaseAccuracy"]` and summarises it as median and SD across reps.
- outputs: `weights_brf_rf`, written into the weights CSV under method "Balanced Random Forest (randomForest)". No downstream consumer uses it (every consumer filters on "Balanced Random Forest").
- parameters: `N_REPS_RF = 3` {stated :60}; `sampsize per class = min class count` {stated :173-175}; `replace = TRUE` {stated :189}
- choices: Uses the unscaled `rf$importance` matrix value rather than `importance(scale=TRUE)` {stated (code reads $importance)}.
- randomness: `set.seed(1000+rep)`

### B4-16 Cross-check importance: multinomial elastic net {diagnostic}
- section / script: pl2_weightFeaturesDataPartitioning.R:210-261, 293-300
- inputs: `mf_current`.
- operation: Centres and scales the predictors (`scale()`) and sets observation weights to 1/class frequency. Runs `cv.glmnet(family="multinomial", alpha=0.5, nfolds=5, nlambda=50, standardize=FALSE)` three times with `set.seed(1000+rep)`. The importance of a feature is the mean absolute coefficient across the 3 classes at `lambda.1se`, with the intercept dropped. The summary is median and SD across reps.
- outputs: `weights_glmnet`, written to the weights CSV under method "Penalized Regression (glmnet)". It is not used downstream.
- parameters: `alpha = 0.5` {stated :214}; `GLMNET_NFOLDS = 5` {stated :62}; `GLMNET_NLAMBDA = 50` {stated :63}; `N_REPS_GLMNET = 3` {stated :61}; `s = "lambda.1se"` {stated :245}
- choices: Inverse-frequency observation weights {stated}. Importance is the mean |coef| over classes {stated}.
- randomness: `set.seed(1000+rep)` (this affects the CV fold assignment)

### B4-17 Dynamic / material predictor classification
- section / script: pl2_weightFeaturesDataPartitioning.R:321-337; functions.R:331-402
- inputs: the full `mf` (current and future rows) and `predictor_names`.
- operation:
  - Inner-joins current and future rows on (x, y). In practice only Norwegian cells match, plus at most one cell shared with the EU block.
  - For each predictor, computes `changed_frac` = the share of matched cells with |fut − cur| > 0, ignoring NA.
  - A predictor is dynamic if changed_frac ≥ 0.5, otherwise static. A warning is printed if 0.01 < changed_frac < 0.9.
  - `shift_sd` = mean(fut − cur) over matched cells ÷ SD of the predictor over all current rows (NO + EU); it is set to 0 if that SD is non-finite or 0.
  - A predictor is material if it is dynamic and |shift_sd| ≥ 0.5.
  - The share of rfsrc median-VI mass on static predictors is printed.
- outputs: `dynamic_info$dynamic`, `$static`, `$material` and `$shift_sd`, which are written into the weights CSV (B4-19).
- parameters:
  - `tol = 0` {stated functions.R:334}
  - `dynamic_frac = 0.5` {stated functions.R:336}
  - `material_sd = 0.5 [SD]` {stated functions.R:337}
  - `ambiguity band = (0.01, 0.9)` {stated functions.R:384}
  - `join key = x, y` {stated functions.R:335}
- choices: Uses the fraction of changed cells rather than the maximum change {stated}. The shift is scaled by the SD across the pooled current training rows {stated}. The future scenario used is ssp370 only {inferred from B4-10}.
- randomness: none

### B4-18 Rank agreement, per-class importance, stability and FOP plots {diagnostic}
- section / script: pl2_weightFeaturesDataPartitioning.R:351-512, 529-539
- inputs: `weights_df`, `importance_brf_rfsrc` and `dynamic_info`.
- operation:
  - Computes the Spearman correlation of each method's feature ranks with the rfsrc ranks.
  - Computes per-class median importance across reps.
  - Draws a faceted importance bar plot, a per-class top-15 plot and a seed-stability plot.
  - Prints CV% for the top 10 features.
  - Draws a pairs plot and `MIAmaxent::plotFOP` for the top 4 rfsrc features on the bog-vs-rest response.
- outputs: `output/pl2/weights_stability.png` and `output/pl2/weights_feature_by_class.csv` (neither is read later in the slice). Plots that are printed but not saved go to the default device.
- parameters: `top features for FOP = 4` {stated :503}; `top for per-class plot = 15` {stated :418}
- choices: none affecting downstream
- randomness: none

### B4-19 Write feature-weight table
- section / script: pl2_weightFeaturesDataPartitioning.R:341-345, 519-527
- inputs: the three weight summaries and `dynamic_info`.
- operation: Row-binds the three methods. The rfsrc method is labelled `"Balanced Random Forest"`. Each row gets the flags dynamic and material and the value shift_sd. Columns are feature, method, median, sd, dynamic, material, shift_sd, sorted by method then descending median.
- outputs: `output/pl2/weights_feature_data_partitioning.csv`, read by B4-20 and B4-25.
- parameters: `METHOD_PRODUCTION = "Balanced Random Forest"` {stated :77}
- choices: The dynamic restriction is recorded as a flag, not applied to the weights {stated}.
- randomness: none

### B4-20 Select DI-ruler weights
- section / script: pl2_freezeDIRuler.R:66-96
- inputs: `modeling_frame_regional.csv` (current rows, NO + EU) and `weights_feature_data_partitioning.csv`.
- operation:
  - `train` = all current rows. Predictors = all columns except scenario, response, dataset, x and y.
  - Weights = the rfsrc median VI for rows with method == "Balanced Random Forest" and dynamic == TRUE, sorted by descending median, keeping only features present among the predictors.
  - `metric_names` = the names of those weights.
- outputs: `weights` (named vector) and `metric_names`.
- parameters: `method filter = "Balanced Random Forest"` {stated :83}; `dynamic only` {stated :83}
- choices: The DI metric uses dynamic predictors only, while the model keeps all predictors {stated}. Raw median VI is used as the weight, with no normalisation {stated}. Negative medians are kept here and zeroed later in B4-22 {stated functions.R:501}.
- randomness: none

### B4-21 Frozen feature scaling
- section / script: pl2_freezeDIRuler.R:100; functions.R:419-425
- inputs: `train[, metric_names]` (all current rows, NO + EU).
- operation: centre = column mean and scale = column SD (both ignoring NA). Any scale that is non-finite or 0 is set to 1.
- outputs: `scaling` (center, scale), stored in the ruler.
- parameters: none
- choices: Scaling comes from the whole pooled current frame, not per fold {stated}.
- randomness: none

### B4-22 DI normalisation constant
- section / script: pl2_freezeDIRuler.R:106-114; functions.R:440-555
- inputs: `train[, metric_names]`, `weights` and `scaling`.
- operation:
  - Scales the training matrix with the frozen centre/scale (degenerate scales → 1), then multiplies each column by its weight, with negative weights set to 0.
  - `set.seed(42)` and draws `m = min(2000, n_train)` anchor rows without replacement.
  - Computes the Euclidean distances (as √ of ‖a‖² + ‖b‖² − 2ab, with negative values clipped to 0) from every anchor to every training row, in blocks of 250 anchors and excluding each anchor's distance to itself.
  - `train_avg_dist` = the mean of all those distances. The 1-row "test" set passed in is a dummy; its DI is discarded.
- outputs: `ruler_fit$train_avg_dist`.
- parameters:
  - `NORM_SAMPLE = 2000 [rows]` {stated :53}
  - `SEED = 42` {stated :54}
  - `block = 250` {stated functions.R:534}
- choices: The mean is taken over anchor-to-all pairs, not all n² pairs {stated}. The distance is weighted Euclidean in the scaled space {stated}.
- randomness: `set.seed(42)` then `sample.int(n_train, 2000)` (functions.R:516-519)

### B4-23 Save frozen DI ruler
- section / script: pl2_freezeDIRuler.R:131-167
- inputs: the results of B4-20 to B4-22.
- operation: Saves a list containing weights, scaling, train_avg_dist, metric_names, predictor_names, n_train, norm_sample and source. Also writes a 4-row summary.
- outputs: `output/pl2/di_ruler_production.rds` (read by B4-29, B4-42 and B4-50) and `output/pl2/di_ruler_summary.csv`.
- parameters: none
- choices: none
- randomness: none

### B4-24 Weight-mass and importance-vs-shift diagnostics {diagnostic}
- section / script: pl2_freezeDIRuler.R:175-247
- inputs: the whole `weights_features` table, **all three methods, unfiltered**.
- operation: Classifies each row as static, dynamic+material or dynamic-not-material. Plots |shift_sd| against median VI. Sums the median VI by status and computes each status's share of the total.
- outputs: `output/pl2/ruler_importance_vs_shift.png`, `output/pl2/ruler_weight_mass.png`, `output/pl2/ruler_weight_mass.csv`.
- parameters: `materiality line = 0.5` {stated :191}
- choices: none affecting downstream
- randomness: none

### B4-25 Load frame and validate the pinned partition axis
- section / script: pl2_partitionDataByTopFeature.R:47-90
- inputs: `modeling_frame_regional.csv`, `output/pl2/scenario_current.tif` (only used for plotting) and `weights_feature_data_partitioning.csv`.
- operation: Keeps the current rows; drops scenario, and drops x and y in a second copy. The axis is fixed to `PARTITION_AXIS = "bio10"`. The script stops unless exactly one "Balanced Random Forest" row exists for bio10 and it is flagged dynamic. Prints bog prevalence.
- outputs: `mf_current`, `mf_current_with_coords`, and `most_important_feature = "bio10"`.
- parameters: `PARTITION_AXIS = "bio10"` {stated config.R:45}
- choices: The axis is fixed in config, not chosen from the data. The only check is that bio10 is dynamic; materiality is not checked {stated}.
- randomness: none

### B4-26 Presence-sorted partitioning along bio10
- section / script: pl2_partitionDataByTopFeature.R:97-128; functions.R:691-849
- inputs: `mf_current` (all current rows, NO + EU, 3 classes) and the bio10 column.
- operation:
  1. Sorts the bog rows by bio10 (`order()`, ties kept in row order) and splits them into k=5 consecutive groups of size floor(n/5), with the first n mod 5 groups getting one extra.
  2. Takes the 4 interior cuts at the midpoints of max(bio10 of group i) and min(bio10 of group i+1); the end intervals are open (−Inf, +Inf).
  3. Assigns each non-bog row (nonpeat and otherpeat) a partition with `findInterval(bio10, cuts)+1`. The intervals are left-closed, so a value equal to a cut goes to the higher partition. Bog rows keep their sorted group.
  4. Gives every row `envelope_side`: "below" if bio10 < min bog bio10, "above" if > max bog bio10, otherwise "inside".
  5. Stops if any row is unassigned; only warns if a partition × class cell is empty.
- outputs: `partitioning_result$partitions` (1..5 per current row) and `$envelope_side`.
- parameters:
  - `k_partitions = 5` {stated :25}
  - `min_presences = 50` {stated :28}; the function stops if n_bog < 5×50 {stated functions.R:723}
  - `presence_level = "bog"` {stated :32}
  - `partition_seed = 42` {stated :35} (no stochastic step uses it)
- choices: Equal bog counts per partition, not equal bio10 widths {stated}. Non-anchor rows are assigned by midpoint tiling, not by overlap with the presence range {stated (code)}. NO and EU are pooled together for partitioning {stated}.
- randomness: none. `set.seed(42)` is called (functions.R:700-702) but nothing random follows.

### B4-27 Partition plots and partition map {diagnostic}
- section / script: pl2_partitionDataByTopFeature.R:135-211
- inputs: the partition result, `mf_current_with_coords` and `scenario_current.tif`.
- operation: Prints each group's bog min/max (labelled "boundaries"). Draws a bio10 histogram per partition and boxplots by partition × class. Rasterises the point partitions (`st_crs(raster_current)`) onto the current grid and plots it.
- outputs: plots only.
- parameters: `histogram bins = 50` {stated :152}
- choices: none
- randomness: none

### B4-28 Write partitioned frame
- section / script: pl2_partitionDataByTopFeature.R:217-239
- inputs: `mf_current_with_coords`, the partition result and `mf`.
- operation: Adds scenario="current", `partition` and `envelope_side` to the current rows. Appends the future rows (partition and envelope_side NA) and orders columns as scenario, partition, envelope_side, response, …. Asserts that the row count equals that of `mf` and that every current row has a partition.
- outputs: `output/pl2/modeling_frame_regional_partitioned_topfeature.csv`, read by B4-29 and B4-42.
- parameters: none
- choices: none
- randomness: none

### B4-29 CV setup: data, predictors, frozen ruler
- section / script: pl2_evaluate.R:41-108, 133-136
- inputs: `modeling_frame_regional_partitioned_topfeature.csv` and `di_ruler_production.rds`.
- operation: `train_data` = current rows with response as a factor. Predictors = all columns except response, partition, envelope_side, dataset, x and y. Loads the ruler and asserts that the ruler weight names are a subset of the predictors. Lists the partitions present (1..5).
- outputs: `train_data`, `predictor_names`, `ruler`, `unique_partitions`.
- parameters: `NTREE = 1000` {stated :41}
- choices: dataset and envelope_side are excluded from the model {stated}.
- randomness: none

### B4-30 Per-fold DI of test rows on the frozen ruler
- section / script: pl2_evaluate.R:159-172; functions.R:440-505, 557-581
- inputs: the fold's training rows and test rows, restricted to `names(weights)` (the metric variables); ruler weights, scaling and train_avg_dist.
- operation: Scales the train and test rows with the frozen centre/scale and multiplies by the weights (negatives → 0). DI = Euclidean distance from each test row to its nearest fold-training row (`FNN::get.knnx`, k=1, kd_tree) ÷ the frozen `train_avg_dist`.
- outputs: `DI_result$DI` (one value per test row).
- parameters: `k = 1` {stated functions.R:567}; `train_avg_dist = ruler value` {stated :164}
- choices: The nearest-neighbour reference is the fold's training rows, while scaling and normalisation come from the production frame {stated}.
- randomness: none. The constant is supplied, so the subsample and seed branch is skipped (functions.R:512).

### B4-31 Per-fold balanced 3-class forest and argmax prediction
- section / script: pl2_evaluate.R:178-217
- inputs: fold training rows (response + all predictors) and fold test rows.
- operation: Drops unused response levels, then fits `rfsrc(response ~ ., ntree=1000, case.wt=make.wt, sampsize=make.size, importance=FALSE, seed=seed)`. Predicts class probabilities for the test rows into a 3-column matrix; a class absent from training gets probability 0. The predicted class is the argmax (`max.col`, ties → first column in nonpeat, otherpeat, bog order).
- outputs: `prob_matrix` and `test_pred_class`.
- parameters: `NTREE = 1000` {stated :41}; `seed = per arm, see B4-33 / B4-34` {stated}; mtry and nodesize are package defaults {guessed}
- choices: No probability threshold, argmax only {stated}. Class balancing uses the rfsrc make.wt/make.size recipe {stated}.
- randomness: rfsrc `seed` argument (a negative integer per fold).

### B4-32 Per-fold metrics (overall, by dataset, by envelope side)
- section / script: pl2_evaluate.R:221-343; functions.R:599-678
- inputs: predicted class, true class and `prob_matrix`.
- operation: Builds a 3×3 confusion table. For each class it computes recall TP/(TP+FN), precision, specificity TN/(TN+FP) (NA when the denominator is 0), and one-vs-rest AUC by the Mann-Whitney rank formula with average ranks for ties. The summary has accuracy, balanced accuracy (mean recall, ignoring NA), macro G-mean, and macro AUC (mean of per-class AUCs, ignoring NA). Macro G-mean is 0 if any recall is 0, otherwise exp(mean(log recall)) ignoring NA. These are computed for slices "all", each dataset value (EU, NO) and each envelope_side value. Each slice row keeps the summary plus recall_* and fpr_* (= 1 − specificity) per class. Fold metadata, DI mean/median/max and n_train are added.
- outputs: per-fold `predictions` (arm, train/test partition, x, y, dataset, envelope_side, response, pred_class, prob_*, DI), `metrics`, `confusion` (overall slice only) and `composition` (train/test counts by dataset × response).
- parameters: `levels = nonpeat, otherpeat, bog` {stated :225}
- choices: Uses macro G-mean over per-class recalls; per-class precision and AUC are computed but not saved {stated}.
- randomness: none

### B4-33 Arm 1: pairwise CV
- section / script: pl2_evaluate.R:361-383
- inputs: `train_data` with partitions 1..5.
- operation: Takes every ordered (test, train) pair of distinct partitions (5×4 = 20, in `expand.grid` order with test varying fastest). For each pair it trains on one partition and tests on another (B4-30 to B4-32).
- outputs: 20 folds of results labelled arm="pairwise".
- parameters: `seed_i = -(1000 + i)`, i = 1..20 (row index of the pair grid) {stated :381}
- choices: The training set is a single partition {stated}.
- randomness: rfsrc seed −1001 … −1020.

### B4-34 Arm 2: leave-one-partition-out CV
- section / script: pl2_evaluate.R:390-399
- inputs: `train_data`.
- operation: For each partition p, trains on all rows with partition ≠ p and tests on partition p.
- outputs: 5 folds labelled arm="lopo", train label "all-but-p".
- parameters: `seed_p = -(2000 + p)` {stated :397}
- choices: none further
- randomness: rfsrc seed −2001 … −2005.

### B4-35 Combine CV results, row accounting, write
- section / script: pl2_evaluate.R:407-445
- inputs: all fold outputs.
- operation: Binds the results. Asserts that each training row is scored exactly once under LOPO and exactly k−1 = 4 times under pairwise (counted on key x, y, dataset, response). Writes the outputs.
- outputs: `output/pl2/predictions_cv_topfeature.csv` (read by B4-42), `output/pl2/metrics_cv_topfeature.csv`, `output/pl2/confusion_cv_topfeature.csv`, `output/pl2/cv_fold_composition.csv`.
- parameters: none
- choices: none
- randomness: none

### B4-36 CV-vs-projection novelty coverage {diagnostic}
- section / script: pl2_evaluate.R:455-569
- inputs: future rows of the partitioned frame (ssp370 block coordinates + 200k sample), all current training rows and the frozen ruler.
- operation:
  - Computes future DI as the nearest-neighbour distance to all current training rows in ruler space ÷ train_avg_dist, for all future rows and for future rows at Norwegian current bog cells (inner join on x, y).
  - Tabulates the median, q90, q99 and max of DI per CV arm against both future sets, and prints the share of future cells at or below the CV q50/q90/q99.
  - Draws density plots.
  - For LOPO bog rows, prints bio10 statistics by DI quartile, including % with bio10 > 17.
- outputs: `output/pl2/cv_novelty_coverage.png` and `output/pl2/cv_novelty_coverage.csv` (not read later in the slice).
- parameters: `quantiles = 0.5, 0.9, 0.99, 1` {stated :484}; `bio10 threshold = 17` {stated :566}
- choices: none affecting downstream
- randomness: none

### B4-37 CV summary tables {diagnostic}
- section / script: pl2_evaluate.R:581-656
- inputs: `metrics_combined` and `confusion_combined`.
- operation: Means and SDs over folds by arm × slice; an arm comparison on the "all" slice; envelope-side tables; DI summaries; and a pooled confusion matrix. All are printed only.
- outputs: console only.
- parameters: none
- choices: none
- randomness: none

### B4-38 Production model fit
- section / script: pl2_predict.R:41-98
- inputs: `modeling_frame_regional.csv` (all current rows, NO + EU), `scenario_current.tif` and `scenario_future.tif`.
- operation: Predictors = all columns except response and dataset (after dropping scenario, x, y). Stops if any predictor is missing from the current raster, and asserts identical layer names between the current and future rasters. Fits `rfsrc(response ~ ., ntree=1000, case.wt=make.wt, sampsize=make.size, importance=TRUE, seed=-42)`.
- outputs: `model_brf`.
- parameters: `NTREE = 1000` {stated :31}; `seed = -42` {stated :91}
- choices: Trains on all rows with no partitioning {stated}. The learner is the same as in CV {stated}.
- randomness: rfsrc seed −42.

### B4-39 Production VI and OOB metrics {diagnostic}
- section / script: pl2_predict.R:103-141
- inputs: `model_brf`.
- operation: Writes the importance table sorted by "all". Takes the OOB class as the argmax of `predicted.oob` (ties → first) and computes multiclass metrics on it (as in B4-32). Writes per-class metrics with accuracy, G-mean and macro AUC appended, and the OOB confusion table.
- outputs: `output/pl2/variable_importance_brf.csv`, `output/pl2/oob_metrics_production.csv`, `output/pl2/oob_confusion_production.csv` (not read later in the slice).
- parameters: none
- choices: none
- randomness: none (beyond the fitted model)

### B4-40 Spatial projection of the 3-class simplex
- section / script: pl2_predict.R:150-194
- inputs: `model_brf` and the scenario rasters (250 m EPSG:3035 Norway: current; ssp370 future; ssp126 future).
- operation: `terra::predict(..., na.rm=TRUE)` with a function that returns `predict.rfsrc()$predicted` columns in nonpeat, otherpeat, bog order. Layers are named `current_*` and `future_*` (6 layers in one file); ssp126 is written separately as `future_ssp126_*`.
- outputs: `output/pl2/rf_local_pred_brf.tif` and `output/pl2/rf_local_pred_brf_ssp126.tif`. Neither is read later in this slice.
- parameters: `na.rm = TRUE` {stated :160}
- choices: The output is probabilities only; no class map is produced {stated}.
- randomness: none

### B4-41 Save production model
- section / script: pl2_predict.R:198
- inputs: `model_brf`.
- operation: `saveRDS`.
- outputs: `output/pl2/model_production_brf.rds` (not read later in the slice).
- parameters: none
- choices: none
- randomness: none

### B4-42 Load CV predictions, freshness checks, join axis feature
- section / script: pl2_fitErrorProfiles.R:118-202
- inputs: `predictions_cv_topfeature.csv`, `di_ruler_production.rds`, and `modeling_frame_regional_partitioned_topfeature.csv` (columns scenario, response, dataset, x, y, partition, bio10).
- operation:
  - Freshness checks (each stops if the first file is older than the second): predictions vs partitioned frame; predictions vs ruler; ruler vs weights CSV.
  - Keeps the "pairwise" and "lopo" arms and builds the fold label "train-test".
  - Left-joins the current partitioned frame on (x, y, dataset, response) to add `partition` and `bio10`. Asserts the row count is unchanged and bio10 has no NA.
- outputs: `preds` (both arms), `frame` and `ruler`.
- parameters: `CV_ARM = "pairwise"` {stated :118}; `COMPARE_ARM = "lopo"` {stated :119}; `AXIS_FEATURE = PARTITION_AXIS = "bio10"` {stated :125, config.R:45}
- choices: The pairwise arm is used for calibration and LOPO only as a reference {stated}.
- randomness: none

### B4-43 Signed bio10 offset from each fold's training bogs
- section / script: pl2_fitErrorProfiles.R:210-242
- inputs: `frame` (bog rows: partition and bio10) and `preds`.
- operation:
  - Each fold's reference is the median bio10 of current bog rows (NO + EU) in that fold's training partitions: the one partition for pairwise, all other partitions for "all-but-p". The script asserts every reference is finite.
  - offset = row bio10 − fold reference.
  - The production reference `axis_ref_production` is the median bio10 of all current bog rows.
  - `preds` is then split into the calibration arm (pairwise) and the comparison arm (lopo).
- outputs: `preds` (pairwise, with offset), `compare` (lopo, with offset), `fold_ref` and `axis_ref_production`.
- parameters: `reference statistic = median of training-bog bio10` {stated :226, 235}
- choices: The reference uses bog rows only and pools both datasets {stated}.
- randomness: none

### B4-44 Area-of-applicability threshold
- section / script: pl2_fitErrorProfiles.R:271-278
- inputs: `preds$DI` for the pairwise arm only (after the filter at :242).
- operation: aoa_threshold = Q75 + 1.5·(Q75 − Q25) of the held-out DI (default `quantile` type 7).
- outputs: `aoa_threshold`, saved in error_profiles.rds and used by B4-53 and B4-55.
- parameters: `fence multiplier = 1.5` {stated :272}; `quantiles = 0.25, 0.75` {stated :271}
- choices: The reference distribution is the held-out DI of the pairwise arm (nearest-neighbour distance to a single training partition) {stated}.
- randomness: none

### B4-45 Binning and per-bin skill metrics
- section / script: pl2_fitErrorProfiles.R:282-349, 390-409
- inputs: arm data (preds or compare) and an axis (offset or DI).
- operation:
  - Bin edges are the quantiles of the axis among bog rows at probabilities 0, 1/8, …, 1, de-duplicated, with the first edge set to −Inf and the last to +Inf. Rows are assigned with `cut(..., include.lowest=TRUE)`, giving right-closed intervals.
  - Per bin: n, n_bog, n_folds (number of distinct folds), axis median/min/max and DI median, plus the multiclass metrics of B4-32 computed on the saved argmax `pred_class` and probabilities: accuracy, macro G-mean, macro AUC, and per class recall, fpr and auc.
  - `separation`: per bin × true class, n and the q10/q25/median/q75/q90 of prob_bog.
- outputs: `profiles` and `separation`.
- parameters: `N_BINS = 8` {stated :131}; `bin quantile probs = seq(0,1,length.out=9)` {stated :329}
- choices: Bins contain equal numbers of bog rows rather than having equal width {stated}. The operating point is the argmax class from CV {stated}.
- randomness: none

### B4-46 Fold-level cluster bootstrap intervals
- section / script: pl2_fitErrorProfiles.R:336, 351-388
- inputs: binned arm data.
- operation:
  - `set.seed(42)`, then 500 replicates. Each replicate resamples the arm's folds with replacement (as many folds as the arm has) and recomputes the per-bin metrics on the stacked rows, keeping the bins fixed.
  - The 95% interval is the 2.5% and 97.5% quantiles (ignoring NA) of macro_auc, auc_bog, recall_bog, fpr_bog and Gmean_macro.
  - lower and upper are set to NA where the bin's original n_folds < 2.
- outputs: `profiles_ci` (bin, n, n_bog, n_folds, axis stats, metric, estimate, lower, upper).
- parameters: `N_BOOT = 500` {stated :133}; `SEED = 42` {stated :134}; `MIN_FOLDS_FOR_CI = 2` {stated :138}; `interval = 2.5%-97.5%` {stated :373-374}; `BOOT_METRICS = macro_auc, auc_bog, recall_bog, fpr_bog, Gmean_macro` {stated :336}
- choices: The resampling unit is the fold, not the row {stated}. Percentile intervals {stated}.
- randomness: `set.seed(42)` is called at the start of each bootstrapped `fit_profiles` call (so twice: offset and DI), then `sample(folds, replace=TRUE)`.

### B4-47 Three profile fits
- section / script: pl2_fitErrorProfiles.R:411-443
- inputs: `preds` (pairwise) and `compare` (lopo).
- operation:
  - `fit_offset`: pairwise on offset, with bootstrap.
  - `fit_di`: pairwise on DI, with bootstrap.
  - `fit_compare`: lopo on offset, without bootstrap (CIs set to NA). LOPO bins come from LOPO's own bog quantiles.
  - Tables are printed.
- outputs: the three fit objects.
- parameters: see B4-45 and B4-46
- choices: The map reads the offset axis; DI profiles are kept for comparison {stated}.
- randomness: see B4-46

### B4-48 Save error profiles
- section / script: pl2_fitErrorProfiles.R:447-475
- inputs: the fits, `axis_ref_production`, `fold_ref`, `aoa_threshold` and `ruler$train_avg_dist`.
- operation: Saves a list (profiles, profiles_ci, separation and breaks for offset; the same for DI; profiles_compare; axis="offset"; axis_feature="bio10"; axis_ref_production; aoa_threshold; cv_arm; n_boot; …) and four CSVs.
- outputs: `output/pl2/error_profiles.rds` (read by B4-50), `error_profiles_by_bin.csv`, `error_profiles_ci.csv`, `error_profiles_by_bin_di.csv`, `error_profiles_by_bin_compare.csv`.
- parameters: none
- choices: none
- randomness: none

### B4-49 Reliability-curve figures {diagnostic}
- section / script: pl2_fitErrorProfiles.R:481-567
- inputs: the fits, `bog_axis` and `aoa_threshold`.
- operation: Plots AUC, recall/fpr and separation boxplots against the bin-median offset, with the LOPO reference drawn as dashed lines. Adds vertical lines at offset 0 and at `bog_edge` = max(bog bio10) − production reference. Also plots the DI profile with the AOA line.
- outputs: `output/pl2/reliability_curve_auc.png`, `reliability_curve_oc.png`, `reliability_separation.png`, `reliability_curve_di.png`.
- parameters: none
- choices: none
- randomness: none

### B4-50 Load inputs for reliability mapping
- section / script: pl2_mapReliability.R:58-113
- inputs: `di_ruler_production.rds`, `error_profiles.rds`, `modeling_frame_regional.csv` (current rows), and the scenario rasters `scenario_current.tif`, `scenario_future.tif` and `scenario_future_ssp126.tif` (named current, future, future_ssp126).
- operation:
  - Freshness checks: profiles vs predictions; predictions vs partitioned frame; ruler vs weights.
  - Reads the profiles, profiles_ci, aoa_threshold, axis_feature (bio10) and axis_ref_production.
  - Asserts axis == "offset" and that bio10 is among the ruler's metric variables.
  - `train` = all current rows.
- outputs: the objects above.
- parameters: `PROFILE_LAYERS = exp_auc_bog←auc_bog, exp_recall_bog←recall_bog, exp_fpr_bog←fpr_bog, exp_macro_auc←macro_auc` {stated :67-72}
- choices: none
- randomness: none

### B4-51 Training reference matrix in ruler space
- section / script: pl2_mapReliability.R:119-126
- inputs: `train[, metric_names]` (all current rows, NO + EU).
- operation: Scales with the frozen centre/scale and multiplies by pmax(weights, 0).
- outputs: `train_ruled`.
- parameters: none
- choices: The map's DI reference is the entire training frame {stated}.
- randomness: none

### B4-52 Skill interpolators on offset
- section / script: pl2_mapReliability.R:132-166
- inputs: `profiles` (pairwise offset bins) and `profiles_ci`.
- operation:
  - For each PROFILE_LAYERS column, builds a linear interpolator with `approxfun` over the bin-median offset, clamped to the end values beyond the outermost bins (`rule=2`).
  - Recall band: uses only the recall_bog bins with non-NA lower and upper. If ≥ 2 such bins exist, builds lower and upper interpolators, clamped (`rule=2`) if every bin has a band and returning NA outside (`rule=1`) otherwise. With fewer than 2 such bins the band is all NA.
- outputs: `interp`, `interp_lo` and `interp_hi`.
- parameters: `rule = 2` for point estimates {stated :133}; `band_rule = 2 if all bins have a CI else 1` {stated :155}
- choices: Linear interpolation on the bin medians, clamped at the ends {stated}.
- randomness: none

### B4-53 Per-scenario reliability rasters
- section / script: pl2_mapReliability.R:173-229
- inputs: each scenario raster (250 m EPSG:3035 Norway) restricted to the metric variables, plus `train_ruled`, `aoa_threshold` and the interpolators.
- operation: Block by block:
  - For cells with all metric variables present, DI = nearest-neighbour distance (k=1, kd_tree) to `train_ruled` ÷ train_avg_dist.
  - offset = bio10 − axis_ref_production (NA where any metric variable is NA).
  - aoa = 1 if DI ≤ aoa_threshold, otherwise 0.
  - exp_auc_bog, exp_recall_bog, exp_fpr_bog and exp_macro_auc are interpolated from offset; exp_recall_bog_lo and exp_recall_bog_hi come from the band.
  - Results are written as FLT4S.
- outputs: `output/pl2/reliability_current.tif`, `reliability_future.tif` and `reliability_future_ssp126.tif`, each with 9 layers: DI, offset, aoa, exp_auc_bog, exp_recall_bog, exp_fpr_bog, exp_macro_auc, exp_recall_bog_lo, exp_recall_bog_hi.
- parameters: `datatype = FLT4S` {stated :188}; `k = 1` {stated :200}
- choices: Skill is read from the offset, while DI is used only for the aoa layer. The skill layers are not set to NA outside the AOA {stated (code)}.
- randomness: none

### B4-54 Scenario reliability summary
- section / script: pl2_mapReliability.R:233-267
- inputs: the reliability rasters.
- operation: For each scenario, over non-NA cells: n_cells, DI median/q90/max, % of cells with DI > aoa_threshold, offset median/q90/max, and exp_recall_bog median/q10. Also prints the future − current shift in median DI and median offset (ssp370 only).
- outputs: `output/pl2/reliability_summary.csv`.
- parameters: `quantiles = 0.90 (DI, offset), 0.10 (recall)` {stated}
- choices: none
- randomness: none

### B4-55 Reliability at Lyngstad raised bogs
- section / script: pl2_mapReliability.R:273-318
- inputs: `data/DMraisedbog.gpkg`, layer `lyngstad-MTYPE_A`, transformed to EPSG:3035, plus the reliability rasters.
- operation:
  - Per polygon, takes the mean of each layer over its cells (`extract(fun=mean, na.rm=TRUE)`).
  - Band coverage = the share of polygon cells with non-NA offset that also have a non-NA exp_recall_bog_lo.
  - Per scenario: n polygons with DI; median polygon-mean DI; % of polygons whose mean DI > aoa_threshold; median and q90 of polygon-mean offset; medians of exp_recall_bog and exp_fpr_bog; and medians of the lo/hi band, reported only if band coverage ≥ 0.5 (otherwise NA).
- outputs: `output/pl2/reliability_at_lyngstad.csv`.
- parameters: `MIN_BAND_COVERAGE = 0.5` {stated :282}; `target CRS = EPSG:3035` {stated :274}
- choices: Polygon-mean aggregation, then the median across polygons {stated}. The AOA test is applied to the polygon-mean DI {stated}.
- randomness: none

### B4-56 Reliability map figures {diagnostic}
- section / script: pl2_mapReliability.R:322-339
- inputs: the reliability rasters.
- operation: Plots DI, offset, exp_recall_bog and aoa for each scenario, and writes 3 PNGs for the future scenario.
- outputs: `output/pl2/reliability_di_future.png`, `reliability_offset_future.png`, `reliability_recall_future.png`.
- parameters: `png 900×900, res 120` {stated}
- choices: none
- randomness: none

---

## Possible defects

1. **Weight-mass diagnostic mixes three methods**: pl2_freezeDIRuler.R:175-219. `diag <- weights_features` is never filtered to `method == "Balanced Random Forest"`. The "share of the unrestricted ruler's weight" in `ruler_weight_mass.csv` and `.png` therefore sums median VI from rfsrc, randomForest MeanDecreaseAccuracy and glmnet |coef| together. These are on incomparable scales, and the predictor count `n` is tripled. `ruler_importance_vs_shift.png` plots three points per feature. The headline share shown here is not the production ruler's share.
2. **AOA threshold and map DI are on different reference sets**: pl2_fitErrorProfiles.R:271-272 vs pl2_mapReliability.R:198-201, 212. The Tukey fence is computed from pairwise held-out DI, which is the distance to a single training partition. The map DI it is compared against is the distance to the full training frame (all partitions, NO + EU). pl2_evaluate.R:127-131 itself says the pairwise and LOPO DI scales differ and that only the full-frame/LOPO scale lines up with the map. Because map DI is systematically smaller, the AOA mask is likely too permissive.
3. **Stale comment on partition gaps (COMMENT≠CODE)**: pl2_freezeDIRuler.R:70-71 says the partitioned subset "drops the rows that fall in partition gaps". The partitioning code tiles the axis completely and asserts nothing is dropped (functions.R:761-803; pl2_partitionDataByTopFeature.R:113, 236-239).
4. **COMMENT≠CODE in partition helper header**: functions.R:682-683 says non-presence rows are assigned "based on feature value overlap" and that "Rows in gaps between partitions are dropped". The code (functions.R:776-804) assigns by midpoint tiling and drops nothing (only NA-feature rows remain unassigned). pl2_partitionDataByTopFeature.R:3 and :30-31 ("assigned by range overlap") describe the same old rule.
5. **COMMENT≠CODE in pl2_predict.R header**: pl2_predict.R:3 says the script "writes the frozen DI ruler". The code does not (it is written in pl2_freezeDIRuler.R:144), and lines 17-19 of the same file say so.
6. **Seed set but unused in partitioning**: pl2_partitionDataByTopFeature.R:35, 102 → functions.R:700-702. `set.seed(42)` is called, but `partition_by_presence_sorting` has no stochastic step. The recorded seed (pl2_partitionDataByTopFeature.R:42) suggests randomness that does not exist. This is harmless but misleading.
7. **rfsrc reproducibility in the VI reps relies on R's RNG**: pl2_weightFeaturesDataPartitioning.R:129-139. `set.seed(1000+rep)` is used, but no `seed=` is passed to `rfsrc`. Reproducibility depends on rfsrc deriving its seed from R's RNG, unlike pl2_evaluate.R:193 and pl2_predict.R:91, which pass `seed` explicitly.
8. **The "frozen ruler = production fit VI" claim is approximate**: pl2_weightFeaturesDataPartitioning.R:22-26 and pl2_predict.R:100-102. The ruler weights are medians from 5 fits with `ntree = 500` (:48), while the production fit uses `ntree = 1000` and seed −42 (pl2_predict.R:31, 91). The production VI written to `variable_importance_brf.csv` is not the quantity used in the ruler.
9. **EU presence coordinates are used without a CRS check or transform**: pl2_createModelingFrame.R:131-147. `st_read(...)` → `st_coordinates()` is used directly as grid x/y on the EPSG:3035 grid, with no `st_transform`. If the layer is in another CRS, `filter(!is.na(cell))` (:145) would silently drop the presences. Presences outside the grid are dropped without a count.
10. **Rows dropped with only a printed count (no assertion)**: Norway `drop_na()` at pl2_createModelingFrame.R:121; EU `drop_na()` at :200; future `drop_na()` at :250 (non-bog block cells and sampled cells with any NA are removed; only bog-cell coverage is asserted at :264-268); presence dedup at :146 (`distinct(cell)` keeps the first per cell); the land-use screen (functions.R:281); bilinear edge losses (functions.R:213-221).
11. **Hard-coded literal in a log message**: pl2_createModelingFrame.R:164 prints "from 701 geometries" regardless of the actual number read.
12. **Production method label repeated as literals instead of a shared constant**: "Balanced Random Forest" appears at pl2_freezeDIRuler.R:60, 83 and pl2_partitionDataByTopFeature.R:82, while `METHOD_PRODUCTION` is defined only in pl2_weightFeaturesDataPartitioning.R:77. If the label is renamed, filters silently match zero rows. In the ruler script that would give an empty `weights` vector with no stop.
13. **`bio10` hard-coded instead of `PARTITION_AXIS`**: pl2_evaluate.R:560-566, along with a hard-coded 17 °C threshold (:566), in the coverage diagnostic.
14. **Precision and per-class AUC computed but not saved (COMMENT≠CODE)**: pl2_evaluate.R:27-28 says aggregate "per-class recall/precision/specificity/AUC" are reported. `slice_metrics` (:246-258) keeps only the summary, recall_* and fpr_*, and `confusion` is saved only for the overall slice.
15. **Inconsistent comments about how many models score each bin**: pl2_fitErrorProfiles.R:305-306 ("On the offset axis this is usually 1 or 2") and pl2_mapReliability.R:137-141 ("that is a minority of bins") describe the LOPO situation. CV_ARM is pairwise, and pl2_fitErrorProfiles.R:23-24 and pl2_mapReliability.R:152-153 say every pairwise bin is scored by 4-6 models. The header at pl2_fitErrorProfiles.R:87-91 discusses LOPO bootstrap intervals, but the code never bootstraps LOPO (:413 `boot = FALSE`).
16. **Skill layers not masked by AOA**: pl2_mapReliability.R:209-216. The header (:40-43) says that past the AOA threshold "the honest statement is 'no estimate'", but the `exp_*` layers are written for every cell, clamped beyond the last bin. AOA is only a separate 0/1 layer. Consumers must apply the mask themselves.
17. **Lyngstad AOA share uses polygon-mean DI**: pl2_mapReliability.R:298, 305. `pct_outside_aoa` tests the polygon mean of DI (and averages the 0/1 aoa layer, unused) rather than the cell-level share. A polygon with some cells outside the AOA can count as inside.
18. **Partition "boundaries" print shows presence extremes, not cuts**: pl2_partitionDataByTopFeature.R:135-142 prints `x_lower`/`x_upper` (bog min/max per group) as "Partition boundaries". The actual assignment cuts are `partitioning_result$boundaries`, which are never printed or saved, so the cut values exist nowhere on disk.
19. **Outputs never used downstream within this slice**: `modeling_frame_predictor_ranges.csv`, `weights_feature_by_class.csv`, `di_ruler_summary.csv`, `ruler_weight_mass.csv`, `cv_novelty_coverage.csv`, `metrics_cv_topfeature.csv`, `confusion_cv_topfeature.csv`, `cv_fold_composition.csv`, `variable_importance_brf.csv`, `oob_*`, `rf_local_pred_brf*.tif`, `model_production_brf.rds`, and the four error-profile CSVs. Some may be consumed by scripts outside the slice. In pl2_predict.R:90, `importance = TRUE` adds cost for a diagnostic-only output.
20. **Empty partition × class cell is only a printed warning**: pl2_partitionDataByTopFeature.R:120-122. A fold missing a class trains a 2-class forest (pl2_evaluate.R:181 `droplevels`) and gives probability 0 to the missing class (:207-213), and execution continues.
21. **Possible inconsistency in the incomplete-row filter**: pl2_weightFeaturesDataPartitioning.R:95-100 drops rows with incomplete predictors, but pl2_freezeDIRuler.R, pl2_evaluate.R, pl2_predict.R and pl2_mapReliability.R use the frame unfiltered. This does no harm only as long as `drop_na()` in pl2_createModelingFrame.R guarantees completeness. Note that `compute_feature_scaling` and `calculate_weighted_di` would propagate NA otherwise.
22. **`n_future_sample = 200000` and `NORM_SAMPLE`, `N_BINS`, `N_BOOT` are script-local**: they are not in config.R. This is consistent with config.R:11-15, which keeps design constants in their own scripts and records them via `record_settings`. Listed only for completeness.
23. **Freshness checks are incomplete**: pl2_mapReliability.R:78-89 does not check that `error_profiles.rds` is newer than `di_ruler_production.rds`, or that the scenario rasters and `modeling_frame_regional.csv` are older than the ruler. pl2_evaluate.R and pl2_freezeDIRuler.R perform no freshness checks.

---

## Files read and written

### Read (inputs)
- `R/config.R`, `R/functions.R` (sourced by every script)
- `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (pl2_createModelingFrame.R:83)
- `output/predictors_regional_250m_Norway_future_EPSG3035.tif` (pl2_createModelingFrame.R:84)
- `output/predictors_regional_250m_Norway_future_ssp126_EPSG3035.tif` (pl2_createModelingFrame.R:105-107)
- `output/pl0/no_block_coords.csv` (pl2_createModelingFrame.R:117)
- `data/DMraisedbog.gpkg`, layer `Presences_EU` (pl2_createModelingFrame.R:131-134)
- `output/pl0/epm_map_cat_250m.tif` (pl2_createModelingFrame.R:142)
- `output/pl0/landuse_screen_250m.tif` (functions.R:251, 274)
- `output/pl0/eu_absence_coords.csv` (pl2_createModelingFrame.R:158)
- `output/pl0/eu_terrain_250m.tif` (pl2_createModelingFrame.R:173)
- `data/CHELSA/1981-2010/CHELSA_*.tif` (functions.R:37-38, 46)
- `data/CHELSA/paleo_derived/paleo_*.tif`, excluding `*n_consecutive*` (functions.R:57-61)
- `output/pipeline_settings.csv` (read-modify-write by `record_settings`, config.R:94-100)
- `output/pl2/modeling_frame_regional.csv` (pl2_weightFeaturesDataPartitioning.R:81; pl2_freezeDIRuler.R:66; pl2_partitionDataByTopFeature.R:47; pl2_predict.R:41; pl2_mapReliability.R:105)
- `output/pl2/weights_feature_data_partitioning.csv` (pl2_freezeDIRuler.R:77; pl2_partitionDataByTopFeature.R:80; mtime only in pl2_fitErrorProfiles.R:166 and pl2_mapReliability.R:86)
- `output/pl2/scenario_current.tif` (pl2_partitionDataByTopFeature.R:49; pl2_predict.R:60; pl2_mapReliability.R:58)
- `output/pl2/scenario_future.tif` (pl2_predict.R:61; pl2_mapReliability.R:59)
- `output/pl2/scenario_future_ssp126.tif` (pl2_predict.R:185; pl2_mapReliability.R:61-64)
- `output/pl2/di_ruler_production.rds` (pl2_evaluate.R:100; pl2_fitErrorProfiles.R:184; pl2_mapReliability.R:91)
- `output/pl2/modeling_frame_regional_partitioned_topfeature.csv` (pl2_evaluate.R:52-59; pl2_fitErrorProfiles.R:191; mtime in pl2_mapReliability.R:84)
- `output/pl2/predictions_cv_topfeature.csv` (pl2_fitErrorProfiles.R:173; mtime in pl2_mapReliability.R:80)
- `output/pl2/error_profiles.rds` (pl2_mapReliability.R:92)
- `data/DMraisedbog.gpkg`, layer `lyngstad-MTYPE_A` (pl2_mapReliability.R:273)

### Written (outputs)
- `output/pipeline_settings.csv` (every script, via `record_settings`)
- pl2_createModelingFrame.R: `output/pl2/scenario_current.tif`, `output/pl2/scenario_future.tif`, `output/pl2/scenario_future_ssp126.tif`, `output/pl2/modeling_frame_summary.csv`, `output/pl2/modeling_frame_predictor_ranges.csv`, `output/pl2/modeling_frame_regional.csv`
- pl2_weightFeaturesDataPartitioning.R: `output/pl2/weights_stability.png`, `output/pl2/weights_feature_data_partitioning.csv`, `output/pl2/weights_feature_by_class.csv`
- pl2_freezeDIRuler.R: `output/pl2/di_ruler_production.rds`, `output/pl2/di_ruler_summary.csv`, `output/pl2/ruler_importance_vs_shift.png`, `output/pl2/ruler_weight_mass.png`, `output/pl2/ruler_weight_mass.csv`
- pl2_partitionDataByTopFeature.R: `output/pl2/modeling_frame_regional_partitioned_topfeature.csv`
- pl2_evaluate.R: `output/pl2/predictions_cv_topfeature.csv`, `output/pl2/metrics_cv_topfeature.csv`, `output/pl2/confusion_cv_topfeature.csv`, `output/pl2/cv_fold_composition.csv`, `output/pl2/cv_novelty_coverage.png`, `output/pl2/cv_novelty_coverage.csv`
- pl2_predict.R: `output/pl2/variable_importance_brf.csv`, `output/pl2/oob_metrics_production.csv`, `output/pl2/oob_confusion_production.csv`, `output/pl2/rf_local_pred_brf.tif`, `output/pl2/rf_local_pred_brf_ssp126.tif`, `output/pl2/model_production_brf.rds`
- pl2_fitErrorProfiles.R: `output/pl2/error_profiles.rds`, `output/pl2/error_profiles_by_bin.csv`, `output/pl2/error_profiles_ci.csv`, `output/pl2/error_profiles_by_bin_di.csv`, `output/pl2/error_profiles_by_bin_compare.csv`, `output/pl2/reliability_curve_auc.png`, `output/pl2/reliability_curve_oc.png`, `output/pl2/reliability_separation.png`, `output/pl2/reliability_curve_di.png`
- pl2_mapReliability.R: `output/pl2/reliability_current.tif`, `output/pl2/reliability_future.tif`, `output/pl2/reliability_future_ssp126.tif`, `output/pl2/reliability_summary.csv`, `output/pl2/reliability_at_lyngstad.csv`, `output/pl2/reliability_di_future.png`, `output/pl2/reliability_offset_future.png`, `output/pl2/reliability_recall_future.png`
- Plots printed without an explicit file go to the R session's default graphics device (e.g. `Rplots.pdf` under Rscript) {inferred}.

Files opened: config.R, functions.R, pl2_createModelingFrame.R, pl2_weightFeaturesDataPartitioning.R, pl2_freezeDIRuler.R, pl2_partitionDataByTopFeature.R, pl2_evaluate.R, pl2_predict.R, pl2_fitErrorProfiles.R, pl2_mapReliability.R
