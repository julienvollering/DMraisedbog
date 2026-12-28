# From the manuscript to the files and scripts behind it

How to use it: find the item, open the script in the last column. Every script's header has a
`REPORTED IN:` line that points the other way, and computations a script keeps without reporting
them are marked `NOT REPORTED:` where they are made.

The chain is always the same. A pipeline script (`R/`) writes to `output/`;
`ms/make_figures.R` turns that into `ms/figures/` and `ms/tables/`, and collects single numbers
in `ms/tables/study_numbers.csv`; `ms/_setup.R` reads the tables, the numbers and a few pipeline
files directly for the inline values, and stops the render if a claim no longer holds.
`make_figures.R` has one section per item, named by the same labels as here.

Paths: `pl0/` and `pl2/` are under `output/`; scripts are under `R/`.
The reasons for past changes are in `ms/shorten/codecheck_*.md`.

## Figures and tables in the main text

| Item | File in `ms/` | Read from | Script |
|---|---|---|---|
| `fig-design` | `figures/fig_design.png` | `pl2/modeling_frame_regional_partitioned_topfeature.csv`; `pl2/scenario_comparison_polygons.csv`; `pl2/error_profiles_bio10_by_forest.csv` (cutoffs); `tables/tbl_partitions.csv` | `pl2_partitionDataByTopFeature`, `pl2_compareScenarios`, `pl2_fitErrorProfiles` |
| `fig-studyarea` | `figures/fig_studyarea.png` | `data/DMraisedbog.gpkg` (survey, domain, presences); `pl2/scenario_current.tif`; `pl2/scenario_comparison_polygons.csv` (which polygons count) | `pl0_collateLyngstad`, `pl0_collateLyngstadExtent`, `pl0_buildEUdomain`, `pl0_collateEuropeanRaisedBog` |
| `fig-occupancy` | `figures/fig_occupancy.png` | A: `pl2/modeling_frame_regional.csv`; B-C: `pl2/occupancy_grid.csv` | `pl2_createModelingFrame`; `pl2_exploreOccupancy` |
| `fig-climatehistory` | `figures/fig_climatehistory.png` | `pl2/climatehistory_{series,future,pixels,coverage}.csv` | `pl2_exploreClimateHistory` |
| `fig-skill` | `figures/fig_skill_bio10.png` | `pl2/error_profiles.rds`; scenario bands: `pl2/reliability_*.tif` | `pl2_fitErrorProfiles`; `pl2_mapReliability` |
| `fig-projection` | `figures/fig_projection.png` | `pl2/rf_local_pred_brf.tif`, `pl2/rf_local_pred_brf_ssp126.tif`; falls in the caption: `pl2/scenario_comparison_area.csv` | `pl2_predict`; `pl2_compareScenarios` |
| `tbl-software` | typed in `ms.qmd` | session info at the end of each `output/logs/*.html` | all |
| `tbl-frame` | `tables/tbl_frame.csv` | `pl2/modeling_frame_summary.csv` | `pl2_createModelingFrame` |
| `tbl-cv` | `tables/tbl_cv.csv` | `pl2/metrics_cv_topfeature.csv`; AUC from `pl2/predictions_cv_topfeature.csv` | `pl2_evaluate` |
| `tbl-transitions` | `tables/tbl_transitions_scenarios.csv` | `pl2/scenario_comparison_polygons.csv` | `pl2_compareScenarios` |

## Supplement

| Item | File in `ms/` | Read from | Script |
|---|---|---|---|
| S1 Text, *Norway* and *Labels* | | `pl0/no_block_*.csv`; typed counts | `pl0_labelNorwayBlock`, `pl0_rasterizePresenceAbsence` |
| S1 Text, *European presences*, *mask* | | `pl0/eu_presence_audit.csv`, `pl0/eu_presence_lineage.csv`, `pl0/eu_mask_summary.csv` | `pl0_collateEuropeanRaisedBog`, `pl0_buildEPMmask` |
| S1 Text, *Land-use and water screen* | | `pl0/landuse_screen_250m.tif` | `pl0_buildLandUseScreen` |
| S1 Text, *Absence draw* | | `pl0/eu_absence_allocation.csv` | `pl0_sampleEUabsences`, `pl0_labelNorwayBlock` |
| S1 Text, *Predictor extraction* | | `pl0/eu_terrain_dem_resolution.csv` | `pl0_downloadCHELSA`, `pl0_prepareCHELSATrace`, `pl0_buildEUterrain`, `pl0_collatePredictors`, `pl2_createModelingFrame` |
| S1 Text, *Dissimilarity index* | | `pl2/weights_feature_data_partitioning.csv`, `pl2/di_ruler_production.rds`, threshold in `pl2/error_profiles.rds` | `pl2_weightFeaturesDataPartitioning`, `pl2_freezeDIRuler`, `pl2_fitErrorProfiles` |
| S1 Text, *Projection domain* | | `ar50_250m_land_EPSG3035.tif` | `pl0_buildAR50landMask` |
| S2 Text | `tables/tbl_climatehistory.csv` | `pl2/climatehistory_*.csv` | `pl2_exploreClimateHistory`; inputs from `pl0_prepareCHELSATraceSeries`, `pl0_prepareEPOCH2`, `pl0_prepareBaselineOffsets` |
| S3 Text (restoration, protection) | `tables/tbl_restoration_protection.csv` | `pl2/restoration_protection_summary.csv` | `pl2_restorationProtection`; registers from `pl0_collateRestorationProtection` |
| S1 Table (predictors) | `tables/tblS_predictors.csv` | importance: `pl2/variable_importance_brf.csv`; shift: `pl2/weights_feature_data_partitioning.csv` | `pl2_predict`; `pl2_weightFeaturesDataPartitioning` |
| S2 Table (partitions) | `tables/tbl_partitions.csv` | `pl2/modeling_frame_regional_partitioned_topfeature.csv` | `pl2_partitionDataByTopFeature` |
| S3 Table (skill in full) | `tables/tbl_cv.csv` | as `tbl-cv` | `pl2_evaluate` |
| S4 Table (prevalence) | `tables/tbl_occupancy.csv` | `pl2/occupancy_grid.csv` | `pl2_exploreOccupancy` |
| S5 Table (skill by bin) | `tables/tbl_bio10_bins.csv` | `pl2/error_profiles.rds`; note: `pl2/model_production_brf.rds` (out-of-bag predictions) | `pl2_fitErrorProfiles`, `pl2_predict` |
| S6 Table (two scenarios) | `tables/tbl_domain_*.csv` | `pl2/scenario_comparison_{climate,area,persistence_cells}.csv`; `pl2/rf_local_pred_brf.tif` | `pl2_compareScenarios`; `pl2_predict` |
| S7 Table (own past) | `tables/tbl_climatehistory.csv` | `pl2/climatehistory_coverage.csv`, `pl2/climatehistory_pixels.csv` | `pl2_exploreClimateHistory` |
| S8 Table (loss criteria) | | `pl2/scenario_comparison_criteria*.csv`, `pl2/calibration_{reference,oob_trees}.csv` | `pl2_calibrationCheck` |
| S9 Table (what separates) | | `pl2/persistence_*.csv` | `pl2_persistenceSeparation` |
| S10 Table (protection) | `tables/tbl_restoration_protection.csv` | `pl2/bog_restoration_protection.csv`, `pl2/restoration_protection_summary.csv` | `pl2_restorationProtection`; registers from `pl0_collateRestorationProtection` |
| S1 Fig (change per polygon) | `figures/fig_lyngstad_change.png` | `pl2/scenario_comparison_polygons.csv`; positions: `pl2/lyngstad_predictions.gpkg` | `pl2_compareScenarios`; `pl2_interpret` |
| S2 Fig (Natura 2000) | `figures/figS_natura7110.png` | `data/Natura2000_end2021_rev1_gpkg/`, `data/Tanneberger/` | drawn from raw data |
| S3 Fig (three axes) | `figures/fig_skill_axes.png` | `pl2/error_profiles.rds` | `pl2_fitErrorProfiles` |

## Numbers in the text that are in no table or figure

| Text | Read from | Script |
|---|---|---|
| Results, *Projected change*: predicted against mapped raised-bog area | `pl2/calibration_footprint.csv` | `pl2_calibrationCheck` |
| Results, *Projected change*: score change at the mapped bogs | `pl2/lyngstad_predictions.gpkg` (SSP3-7.0), `pl2/scenario_comparison_polygons.csv` (SSP1-2.6) | `pl2_interpret`, `pl2_compareScenarios` |
| Methods, *Study system*, and Results, *Where the future takes*: climate of today's raised-bog cells under SSP1-2.6 | `pl2/occupancy_future_bog_cells.csv` | `pl2_exploreOccupancy` |
| Results, *Reliability*: cells and bogs outside the area of applicability | `pl2/reliability_summary.csv`, `pl2/reliability_at_lyngstad.csv` | `pl2_mapReliability` |
| Results, *Where the future takes*: one-degree squares of warm evidence | `pl2/occupancy_warm_evidence_cells.csv` | `pl2_exploreOccupancy` |

## Files in `output/` that no manuscript item reads

These are intermediate layers one script writes for another, or checks:

- Predictor stacks: `predictors_regional_250m_*.tif`, `eu_working_grid_5km_EPSG3035.tif`,
  `ar50_*`, `pl0/eu_terrain_250m.tif`, `pl0/chelsa_trace/`, `pl2/scenario_*.tif`.
- Labels and candidate cells of the training data: `presence_coords_regional.csv`,
  `absence_coords_regional.csv`, `pl0/epm_boglike_250m.tif`, `pl0/epm_coverage_250m.tif`,
  `pl0/epm_map_cat_250m.tif`, `pl0/eu_exclusion_mask_250m.tif`, `pl0/eu_absence_coords.csv`.
- The model: `pl2/model_production_brf.rds` (read for the S5 Table note only).
- Caches, slow to rebuild: every `*_parts` folder, indexed by `pl0/landuse_parts_index.csv`.
- Bookkeeping: `run_manifest.csv`, `pipeline_settings.csv`, `logs/`, `_previous/` (last run's
  summaries, for RUNALL's comparison), `audit_digest.html`.
- Checks: `pl0/*_allocation.*`, `pl0/eu_presences_*.png`, `pl0/eu_domain_area_by_country.csv`, `pl0/*_landuse_screen.png`, `pl0/epm_map_cat_summary.csv`,
  `pl2/projection_domain_summary.csv`, `pl2/occupancy_grid_bio12.csv`,
  `pl2/error_profiles_axis_comparison.csv`, `pl2/persistence_block_curves.png`,
  `pl2/oob_metrics_production.csv`, `pl2/oob_confusion_production.csv`, `pl2/lyngstad_transitions.csv`,
  `pl2/scenario_comparison_lost_to.csv`, `pl2/weights_feature_by_class.csv`,
  `pl2/weights_stability.png`, `pl2/ruler_weight_mass.csv` and the other summary files listed in
  `SUMMARY_FILES` (`R/config.R`).
- `_archive/<date>/`: outputs nothing uses any more, moved by `tools/archive_outputs.R`; each
  folder's `LOG.csv` says which script wrote a file and why it was moved.
