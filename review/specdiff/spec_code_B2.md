# Code spec B2: climate, paleoclimate and predictor-stack preparation (pl0 slice)

Scripts in run order: `pl0_downloadCHELSA.R` → `pl0_prepareCHELSATrace.R` → `pl0_prepareCHELSATraceSeries.R` → `pl0_prepareEPOCH2.R` → `pl0_prepareBaselineOffsets.R` → `pl0_collatePredictors.R`. Shared helpers: `config.R`, `functions.R`. The scripts source these as `R/config.R` and `R/functions.R`.

Shared constants used across the slice (config.R):
- `FUTURE_SCENARIO = "ssp370"` (config.R:21), `FUTURE_GCM = "GFDL-ESM4"` (config.R:22), `MILD_SCENARIO = "ssp126"` (config.R:29), `FUTURE_SCENARIOS = c("ssp370","ssp126")` (config.R:30).
- `scenario_suffix(ssp)` returns `""` for ssp370 and `"_<ssp>"` for any other scenario (config.R:33).
- `THRESHOLD_VARS = c("gdd5","gdd10","gst","swe","gsp")` (config.R:61), `SENTINEL_VARS = "gsp"` (config.R:70), `MAX_PLAUSIBLE = c(gsp = 1e5)` mm (config.R:71).
- `record_settings(script, ...)` (config.R:80-102) replaces that script's rows in `output/pipeline_settings.csv`. Vector values are joined with ";". It has no effect on the data.

No script in this slice uses randomness. None of them calls `set.seed`, `sample` or any other stochastic function.

---

### B2-01 Discover CHELSA v2.1 bioclim variables
- section / script: pl0_downloadCHELSA.R:33-151 (plus `url_exists` at :100-110)
- inputs: Remote CHELSA v2.1 bucket `https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim` (:61-68). The files are global GeoTIFFs at 30 arcsec in WGS84 (resolution not stated in this script).
- operation: The script tests 33 candidate variable codes. For each one it opens an R `url()` connection to the current-period file `<var>/1981-2010/CHELSA_<var>_1981-2010_V.2.1.tif` and to the future-period file `<var>/2071-2100/GFDL-ESM4/ssp370/CHELSA_gfdl-esm4_ssp370_<var>_2071-2100_V.2.1.tif`. A variable is kept only if both connections open without an error or warning. The availability test uses only the primary scenario (`scenario`); it does not test ssp126.
- outputs: `variables_to_download` (= `common_vars` = `available_vars`), used by B2-02 and B2-03.
- parameters:
  - `candidate_vars = bio01…bio19, fcf, gdd0, gdd5, gdd10, gsl, gsp, gst, ngd0, ngd5, ngd10, npp, scd, swe` (33 codes) {stated} (:82-97)
  - `current_period = "1981-2010"` {stated} (:33)
  - `future_period = "2071-2100"` {stated} (:34)
  - `scenario = "ssp370"` {inferred from FUTURE_SCENARIO, config.R:21} (:39)
  - `gcm_model = "GFDL-ESM4"`, lower-cased to `gfdl-esm4` in file names {inferred from FUTURE_GCM, config.R:22} (:74, :123)
  - `norway_extent = ext(4, 32, 57, 72)` [deg, WGS84] {stated} (:46-51). It is defined but never used.
- choices: All variables available in both periods are downloaded and none is filtered out (:151) {stated}. Availability is decided by whether a connection opens, not by checking the HTTP status or the file content {stated}.
- randomness: none

### B2-02 Download current-period CHELSA files
- section / script: pl0_downloadCHELSA.R:157-209
- inputs: Discovered variables from B2-01. Remote global 1981-2010 files.
- operation: For each variable, the script downloads `CHELSA_<var>_1981-2010_V.2.1.tif` with `download.file(mode="wb", quiet=TRUE, timeout=300)` into `data/CHELSA/1981-2010/`. It skips the variable if a local file already exists. Errors are swallowed. A file that exists afterwards with size > 0 is reported as saved. An empty file is deleted and an error message is printed, but the script carries on.
- outputs: `data/CHELSA/1981-2010/CHELSA_<var>_1981-2010_V.2.1.tif` (global, unprocessed).
- parameters:
  - `timeout = 300` [s] {stated} (:192). See the defects section: `download.file` has no `timeout` formal argument.
  - `mode = "wb"` {stated} (:190)
- choices: Downloads are global, not cropped (the Norway box is unused) {stated}. An existing file is never re-downloaded or validated at this stage {stated}.
- randomness: none

### B2-03 Download future-period CHELSA files for each SSP
- section / script: pl0_downloadCHELSA.R:215-284
- inputs: Discovered variables from B2-01. Remote global 2071-2100 GFDL-ESM4 files.
- operation: The same procedure as B2-02, run for each `ssp` in `FUTURE_SCENARIOS` (ssp370, then ssp126). The URL is `<var>/2071-2100/GFDL-ESM4/<ssp>/CHELSA_gfdl-esm4_<ssp>_<var>_2071-2100_V.2.1.tif` and the file is saved to `data/CHELSA/2071-2100/`.
- outputs: `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_{ssp370,ssp126}_<var>_2071-2100_V.2.1.tif`.
- parameters:
  - `ssp_scenarios = c("ssp370","ssp126")` {inferred from FUTURE_SCENARIOS, config.R:30} (:40)
  - `gcm_model = GFDL-ESM4` {inferred, config.R:22} (:74)
  - `timeout = 300` [s] {stated} (:264)
- choices: One GCM only (GFDL-ESM4) {stated}. The variable list was discovered for ssp370 only and is applied unchanged to ssp126 {stated}.
- randomness: none

### B2-04 Define the TraCE21k paleo time slices and variables; record settings
- section / script: pl0_downloadCHELSA.R:300-329
- inputs: none (constants)
- operation: The time slices in TraCE "hundred-year" units are `c(seq(-140, 0, by=5), seq(0, 20, by=5))`. This gives 34 entries, with 0 duplicated, so 33 unique slices. In the TraCE convention used elsewhere in this slice (age b2k = (20 − time)·100; pl0_prepareCHELSATraceSeries.R:28) the range is 16 ka to 0 ka at 500-year spacing. The variables are bio01, bio12, glz and orog. Settings are written to the registry.
- outputs: `paleo_time_slices_hundreds` and `paleo_bioclim_vars` (used by B2-05). Rows in `output/pipeline_settings.csv`.
- parameters:
  - `interval_years = 500` [yr] {stated} (:300)
  - slice step `= interval_years/100 = 5` [hundred-yr units] {inferred} (:302-303)
  - slice range `= -140 … 20` [hundred-yr units] {stated} (:302-303)
  - `paleo_bioclim_vars = bio01 (annual mean temperature), bio12 (annual precipitation), glz (ice sheet surface altitude), orog (surface altitude)` {stated} (:310-315)
- choices: 500-year spacing from 16 ka {stated}. The comment at :298-299 cites Karger et al. 2023, fig. S1.
- randomness: none

### B2-05 Download CHELSA-TraCE21k paleo files
- section / script: pl0_downloadCHELSA.R:331-417 (`format_trace_time` at :334-342)
- inputs: Remote `https://os.zhdk.cloud.switch.ch/chelsa01/chelsa_trace21k/global/bioclim/<var>/` (:331).
- operation: For each slice × variable, the script builds `CHELSA_TraCE21k_<var>_<time>_V.1.0.tif`. Negative times are written as `-%03d` (e.g. `-140`) and non-negative times as `%04d` (e.g. `0020`). The file is downloaded into `data/CHELSA/paleo/` with the same skip, error and empty-file logic as B2-02. The duplicated slice 0 is skipped on its second pass because the file then exists.
- outputs: `data/CHELSA/paleo/CHELSA_TraCE21k_{bio01,bio12,glz,orog}_<time>_V.1.0.tif`. That is 33 slices × 4 variables = 132 files (global, unprocessed).
- parameters:
  - `timeout = 300` [s] {stated} (:396)
- choices: Whole global files are downloaded {stated}.
- randomness: none

### B2-06 Integrity check of all downloaded CHELSA files over the European window {diagnostic}
- section / script: pl0_downloadCHELSA.R:437-479
- inputs: Every file under `data/CHELSA/` (recursive) whose name matches `CHELSA_.*\.tif$`, i.e. the current, future and paleo files.
- operation: For each file the script intersects the raster extent with `ext(-10, 35, 35, 72)`, crops to it and computes `global(..., "max", na.rm=TRUE)`. This forces a full read of that window. Any error or warning is recorded, and if any are recorded the script `stop()`s and lists the files. It produces no data. It is a gate that halts the run on corruption. Files that are absent (for example because a download failed) are not detected.
- outputs: none (console only; may stop).
- parameters:
  - `check_ext = ext(-10, 35, 35, 72)` [deg, WGS84] {stated} (:437). It duplicates the crop extent used in pl0_collatePredictors.R:144.
- choices: The script stops rather than deleting corrupt files {stated}. Warnings are treated as failures {stated} (:461).
- randomness: none

### B2-07 Index the TraCE files and check that time slices match
- section / script: pl0_prepareCHELSATrace.R:39-123
- inputs: `data/CHELSA/paleo/CHELSA_TraCE21k_{bio01,bio12,glz,orog}_*.tif` (from B2-05).
- operation: The script lists the files for each variable and parses the time from the file name with the regex `(?<=_)[-0-9]+(?=_V\.1\.0\.tif$)`, converted with `as.integer`. It sorts by time ascending (oldest first) and `stop()`s unless all four variables have identical time vectors.
- outputs: `time_slices` (expected −140 … 20 by 5; 33 values), `n_times`, and per-variable file tables.
- parameters: none beyond the file patterns (:42-61).
- choices: Every file present in the folder is used, so the slice set is whatever is on disk {stated}.
- randomness: none

### B2-08 Crop the TraCE rasters to the European extent
- section / script: pl0_prepareCHELSATrace.R:126-197 (`crop_and_stack` :134-173)
- inputs: The global TraCE GeoTIFFs (WGS84, native CHELSA-TraCE resolution of about 30 arcsec).
- operation: Each file is cropped to `ext(-10, 35, 35, 72)` and written as LZW-compressed `data/CHELSA/temp_cropped/<var>_<time>.tif`. If every expected temp file already exists, the existing files are reused. The cropped files are stacked per variable and the layers are named `<var>_<time>`. No unit conversion is applied: bio01 stays in whatever unit terra returns after applying the file's scale and offset.
- outputs: `bio01_stack`, `bio12_stack`, `glz_stack`, `orog_stack` (33 layers each, oldest to newest).
- parameters:
  - `eu_extent_wgs84 = ext(-10, 35, 35, 72)` [deg] {stated} (:26)
  - compression `LZW` {stated} (:159)
- choices: The native resolution is kept, with no resampling {stated}. Temp files are reused without checking whether they are stale {stated}.
- randomness: none

### B2-09 Ice-free-land mask per time slice
- section / script: pl0_prepareCHELSATrace.R:231-235
- inputs: `glz_stack` and `orog_stack` (B2-08).
- operation: For each cell and slice, `icefreeland = (glz <= 10 OR glz is NA) AND (orog > 0)`. Standard R three-valued logic applies, so an NA in orog gives NA when the glz term is TRUE and FALSE otherwise. `plot()` is diagnostic. COMMENT≠CODE: the comments at :17 and :230 state "glz <= 10m AND orog > 0", but the code also counts NA glz as ice-free.
- outputs: `ice_free_land_stack` (33 logical layers named `icefreeland_<time>`). Only computed when the B2-10 outputs do not already exist (:214-227).
- parameters:
  - `ice_threshold = 10` [m, glz] {stated} (:29)
  - `sea_threshold = 0` [m, orog] {stated} (:31)
- choices: A missing glz value is treated as no ice {stated in code}. "Above sea level" is defined as orog > 0 of the same slice {stated}.
- randomness: none

### B2-10 Years since deglaciation and number of consecutive ice-free slices
- section / script: pl0_prepareCHELSATrace.R:201-325
- inputs: `ice_free_land_stack` (B2-09). `time_slices`.
- operation: `years_bp = (max(time_slices) − time_slices)·100`, which gives 16000 … 0 at 500-year steps. Per cell (`terra::app`):
  - If the most recent slice is NA, the cell gets (NA, NA).
  - If the most recent slice is not ice-free land, the cell gets (0, 0).
  - Otherwise the code walks from the newest slice backwards. It counts consecutive TRUE slices (`n_consecutive`) and adds `years_bp[i-1] − years_bp[i]` for each TRUE slice with i > 1. It stops at the first FALSE or NA.

  Net result: if the run of ice-free slices starts at index k ≥ 2, then `years = years_bp[k−1]`, the age of the preceding non-ice-free slice. For example, a cell first ice-free at the 10 ka slice gets 10 500. If k = 1, then `years = years_bp[1] = 16000`, which is the same value as for k = 2. The minimum non-zero value is 500, for a cell ice-free only in the present slice.

  If both output files already exist they are loaded instead of recomputed (:214-226). The `minmax` and `plot` calls are diagnostic.
- outputs: `data/CHELSA/paleo_derived/paleo_years_icefreeland_EUextent_EPSG4326.tif` (layer `paleo_years_icefreeland`, years). `data/CHELSA/paleo_derived/paleo_icefree_n_consecutive_EUextent_EPSG4326.tif` (layer `paleo_icefree_n_consecutive`, count). `n_consecutive_icefree` is used in B2-11. The n_consecutive file is excluded from the predictor stack later (functions.R:61).
- parameters:
  - present reference `= max(time_slices) = 20` {inferred from data} (:243)
  - slice spacing 500 yr {inferred from B2-04}
  - max years value 16000 {inferred}
- choices: Each ice-free slice is credited with the full interval back to the previous (older) slice {stated in code}. NA slices are treated as a break, the same as ice-covered {stated}. Cells not ice-free in the present are set to 0, not NA {stated}.
- randomness: none

### B2-11 Climate over the consecutive ice-free period (mean and sum of bio01 and bio12)
- section / script: pl0_prepareCHELSATrace.R:343-410 (`calc_paleo` :343-367)
- inputs: `bio01_stack` and `bio12_stack` (B2-08), each combined with `n_consecutive_icefree` as the last layer.
- operation: For each cell with count n, the script computes `mean(...)` or `sum(...)` (with `na.rm=TRUE`) over the n most recent slices (columns `n_times−n+1 … n_times`, which include the present slice). If n is NA the result is NA. If n = 0 the result is 0, for both mean and sum. A sum is a plain sum of slice values and is not multiplied by the 500-year interval.
- outputs: `paleo_bio01_mean_icefree`, `paleo_bio12_mean_icefree`, `paleo_bio01_sum_icefree`, `paleo_bio12_sum_icefree`.
- parameters:
  - `na.rm = TRUE` inside the window {stated} (:364)
  - fill for n = 0 `= 0` {stated} (:361-362)
- choices: The window is the contiguous run of ice-free slices ending at the present {stated}. Cells that are currently ice-covered or at or below sea level get 0, not NA {stated}. Temperature is not converted from the file's unit (see defects) {stated by omission}.
- randomness: none

### B2-12 Climate over the whole 16 ka series (mean and sum of bio01 and bio12)
- section / script: pl0_prepareCHELSATrace.R:414-438
- inputs: `bio01_stack` and `bio12_stack` (33 slices, −140 … 20).
- operation: Per cell, `mean` or `sum` with `na.rm=TRUE` across all slices. The result is NA only if every slice is NA. The ice and land state is not considered.
- outputs: `paleo_bio01_mean_16ka`, `paleo_bio12_mean_16ka`, `paleo_bio01_sum_16ka`, `paleo_bio12_sum_16ka`.
- parameters:
  - number of slices 33 {inferred from B2-04}
- choices: Slices are weighted equally {stated}. A sum is a sum over slices, not an integral over time {stated}.
- randomness: none

### B2-13 Write the paleo-derived rasters and delete the temp files
- section / script: pl0_prepareCHELSATrace.R:442-512
- inputs: The 8 rasters from B2-11 and B2-12.
- operation: The rasters are written as GeoTIFF (no compression option) and `data/CHELSA/temp_cropped` is deleted.
- outputs: `data/CHELSA/paleo_derived/paleo_{bio01,bio12}_{mean,sum}_{icefree,16ka}_EUextent_EPSG4326.tif` (8 files, WGS84, extent −10…35 E, 35…72 N, native resolution). Together with `paleo_years_icefreeland` these are the 9 paleo predictors read by B2-22.
- parameters: none
- choices: none
- randomness: none

### B2-14 TraCE21k centennial time series over Norway (remote window read)
- section / script: pl0_prepareCHELSATraceSeries.R:36-121 (`read_slice` :78-104)
- inputs: Remote CHELSA-TraCE21k COGs read via `/vsicurl/` from `https://os.zhdk.cloud.switch.ch/chelsa01/chelsa_trace21k/global/bioclim/<var>/CHELSA_TraCE21k_<var>_<time>_V.1.0.tif`.
- operation: For each of 4 variables × 101 slices (time −80 … 20 by 1, i.e. 10 ka to 0 ka in centennial steps), the script crops the remote raster to `ext(4, 32, 57, 72)`. For bio10 and bio06 it subtracts 273.15, treating the stored values as Kelvin and converting to °C. Each slice is cached as an LZW-compressed `data/CHELSA/trace_series_cache/<var>_<t>.tif`. A failed read is retried once and then the script `stop()`s. The slices are stacked into one file per variable with layers named `t<time>`. A variable is skipped if its output file already exists.
- outputs: `data/CHELSA/paleo_derived/trace_series_{bio10,bio12,bio18,bio06}_Norway.tif` (101 layers each, WGS84, native resolution). No other script in this slice reads them; per the comments they are for pl2_exploreClimateHistory.R.
- parameters:
  - `SERIES_VARS = bio10, bio12, bio18, bio06` {stated} (:36)
  - `TEMPERATURE_VARS = bio10, bio06` {stated} (:37)
  - Kelvin offset `= 273.15` {stated} (:88)
  - `SERIES_TIMES = seq(-80, 20, by=1)` [hundred-yr units] {stated} (:41)
  - `NORWAY_EXT = ext(4, 32, 57, 72)` [deg] {stated} (:44)
  - retries `= 2 attempts` {stated} (:83)
- choices: A remote read is used instead of a download {stated}. Output is kept apart from `data/CHELSA/paleo` {stated}. Precipitation variables are not rescaled {stated}.
- randomness: none

### B2-15 TraCE series range checks and cache removal {diagnostic}
- section / script: pl0_prepareCHELSATraceSeries.R:128-141
- inputs: The four series stacks (B2-14).
- operation: For each variable the script asserts `nlyr == 101`. It then takes the range of layer `t20` over the window. Temperatures must lie in (−60, 40). Precipitation must have a minimum ≥ 0 and a maximum < 10000. Finally it deletes `data/CHELSA/trace_series_cache`.
- outputs: none (gate; the cache is removed).
- parameters:
  - temperature bounds `-60, 40` [°C] {stated} (:134)
  - precipitation bounds `0, 10000` [mm] {stated} (:136)
- choices: Only the last slice is checked {stated}.
- randomness: none

### B2-16 Download EPOCH-2 NetCDFs
- section / script: pl0_prepareEPOCH2.R:25-49
- inputs: `https://www.ncei.noaa.gov/pub/data/paleo/pollen/epoch2/{epoch-2.nc, epoch-2_uncertainties.nc}`.
- operation: Each file is downloaded into `data/EPOCH2/` if it is not already present. There is no tryCatch, so a download error stops the script.
- outputs: `data/EPOCH2/epoch-2.nc`, `data/EPOCH2/epoch-2_uncertainties.nc`.
- parameters:
  - `EPOCH2_URL` as above {stated} (:25)
- choices: none
- randomness: none

### B2-17 Crop and write the EPOCH-2 anomaly layers over Norway
- section / script: pl0_prepareEPOCH2.R:53-66
- inputs: EPOCH-2 on a 1° grid (per the comment: 28.5–71.5 N, 11.5 W–50.5 E, 13 slices). Subdatasets `tanom_jja` (°C) and `panom_ann` (mm/day). From the uncertainties file, every layer whose name starts with `tanom_jja_se_`.
- operation: For each variable the script asserts that there are 13 layers and crops to `ext(3, 33, 56, 73)`. It renames the layers in file order to `a12000, a11000, …, a1000, a100` (ages in cal BP) and writes the result without compression. The layer order in the file is assumed, not read from the time dimension.
- outputs: `data/EPOCH2/epoch2_{tanom_jja,panom_ann,tanom_jja_se}_Norway.tif`. No other script in this slice reads them.
- parameters:
  - `EPOCH2_AGES = 12000, 11000, …, 1000, 100` [cal BP] {stated} (:27)
  - `NORWAY_EXT = ext(3, 33, 56, 73)` [deg] {stated} (:31)
- choices: The data are not regridded or converted, so they stay anomalies relative to 100 cal BP {stated}.
- randomness: none

### B2-18 EPOCH-2 baseline and magnitude checks {diagnostic}
- section / script: pl0_prepareEPOCH2.R:72-77
- inputs: The cropped `tanom_jja`.
- operation: The script asserts that every non-NA value of layer `a100` has |value| < 1e-6, and that every value in every layer has |value| < 15 °C. `panom_ann` and `tanom_jja_se` are not checked.
- outputs: none (gate)
- parameters:
  - `1e-6` {stated} (:74)
  - `15` [°C] {stated} (:77)
- choices: none
- randomness: none

### B2-19 Download the Berkeley Earth gridded temperature
- section / script: pl0_prepareBaselineOffsets.R:31-54
- inputs: `https://berkeley-earth-temperature.s3.us-west-1.amazonaws.com/Global/Gridded/Complete_TAVG_LatLong1.nc` (land, 1°, monthly anomalies).
- operation: The file is downloaded if absent.
- outputs: `data/BerkeleyEarth/Complete_TAVG_LatLong1.nc`.
- parameters:
  - `BE_URL` {stated} (:31)
- choices: none
- randomness: none

### B2-20 JJA period means and baseline offsets
- section / script: pl0_prepareBaselineOffsets.R:35-83
- inputs: Subdataset `temperature` of the Berkeley Earth file.
- operation: Layer k is assigned to year `1750 + (k−1) %/% 12` and month `(k−1) %% 12 + 1`. This indexing is assumed, not read from the time variable. For a period, the script selects the June, July and August layers of the years in that period (inclusive) and crops to `ext(3, 33, 56, 73)`. It stops if any cell that is non-NA in the last selected layer is NA in any selected layer. It then takes the cell-wise mean over all selected months, with each month weighted equally.

  Two offsets are computed: `D_epoch2 = mean_JJA(1981–2010) − mean_JJA(1850–1900)` and `D_trace = mean_JJA(1981–2010) − mean_JJA(1900–1990)`.
- outputs: `data/BerkeleyEarth/baseline_offsets_jja_Norway.tif` (2 layers, `D_epoch2` and `D_trace`, in °C, on the 1° BE grid). No other script in this slice reads it.
- parameters:
  - `PERIOD_BASELINE = 1981–2010` {stated} (:35)
  - `PERIOD_EPOCH2 = 1850–1900` {stated} (:36)
  - `PERIOD_TRACE = 1900–1990` {stated} (:37)
  - `JJA = 6:8` [months] {stated} (:38)
  - `NORWAY_EXT = ext(3, 33, 56, 73)` [deg] {stated} (:40)
  - start of the time axis `= January 1750` {stated} (:60)
- choices: One observational product is used for both offsets {stated}. A plain mean over month layers is used, with no day weighting {stated}. Both period ends are inclusive {stated}.
- randomness: none

### B2-21 Offset plausibility checks {diagnostic}
- section / script: pl0_prepareBaselineOffsets.R:89-94
- inputs: `offsets` (B2-20).
- operation: The script prints the min, mean and max of each layer. It asserts that the spatial mean of `D_epoch2` lies in (0, 2.5) °C and that the maximum of |`D_trace`| is < 2 °C.
- outputs: none (gate)
- parameters:
  - `0`, `2.5`, `2` [°C] {stated} (:91-93)
- choices: none
- randomness: none

### B2-22 Load the native predictor stacks
- section / script: pl0_collatePredictors.R:50-70. Helpers: functions.R:34-53 (`chelsa_native_stack`) and functions.R:56-68 (`paleo_native_stack`).
- inputs:
  - `data/CHELSA/1981-2010/CHELSA_*.tif`
  - `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_ssp370_*.tif`
  - `data/CHELSA/paleo_derived/paleo_*.tif`, excluding any file name containing `n_consecutive`
- operation: The file lists are sorted and stacked. CHELSA layer names are extracted with `(?<=CHELSA_).+(?=_1981)` (current) or `(?<=CHELSA_gfdl-esm4_ssp370_).+(?=_2071)` (future), which gives e.g. `bio01`. Paleo layer names are the file names minus `_EUextent_EPSG4326.tif`, which gives 9 layers: the 8 from B2-11/B2-12 plus `paleo_years_icefreeland`. Settings are recorded.
- outputs: `chelsa_past_stack`, `chelsa_future_stack`, `paleo_stack` (all WGS84, native resolution).
- parameters:
  - `ssp = FUTURE_SCENARIO = ssp370` {inferred, functions.R:34 default}
  - `eu_working_grid_m = 5000` and `norway_grid_m = 250` (registry only) {stated} (:57-58)
- choices: `paleo_icefree_n_consecutive` is excluded {stated, functions.R:61}.
- randomness: none

### B2-23 Check current and future CHELSA layer sets and scale/offset {diagnostic}
- section / script: pl0_collatePredictors.R:79-106
- inputs: `chelsa_past_stack`, `chelsa_future_stack`.
- operation: The script `stop()`s if the layer-name sets differ. It also stops if any layer's stored scale factor or offset (`terra::scoff`) differs between current and future by more than 1e-9. The mild scenario (ssp126) is not checked here.
- outputs: none (gate)
- parameters:
  - tolerance `1e-9` {stated} (:98)
- choices: The check compares metadata, not values {stated}.
- randomness: none

### B2-24 EU+Norway domain polygon
- section / script: pl0_collatePredictors.R:112-131
- inputs: Natural Earth country polygons (`rnaturalearth::ne_countries(continent="europe", scale=10)`).
- operation: The script keeps rows whose `name` is one of the 27 listed EU member states or "Norway". It transforms them to EPSG:3035 and unions them into one polygon. There is no check that all 28 names matched.
- outputs: `mask_polygon` (sf, EPSG:3035).
- parameters:
  - `scale = 10` (1:10 m Natural Earth) {stated} (:114)
  - country list: Austria, Belgium, Bulgaria, Croatia, Cyprus, Czechia, Denmark, Estonia, Finland, France, Germany, Greece, Hungary, Ireland, Italy, Latvia, Lithuania, Luxembourg, Malta, Netherlands, Poland, Portugal, Romania, Slovakia, Slovenia, Spain, Sweden, plus Norway {stated} (:118-126)
- choices: The domain is EU27 + Norway, with countries pre-filtered to Natural Earth continent "europe" {stated}.
- randomness: none

### B2-25 5 km EU template
- section / script: pl0_collatePredictors.R:135-142
- inputs: none
- operation: The script creates an EPSG:3035 raster with extent x 2 000 000–7 000 000 and y 1 000 000–5 500 000 at 5000 m resolution (1000 columns × 900 rows).
- outputs: `template_5km`. Its origin (xmin = 2 000 000, ymin = 1 000 000) is reused in B2-30.
- parameters:
  - extent `2e6, 7e6, 1e6, 5.5e6` [m, EPSG:3035] {stated} (:135-140)
  - `resolution = 5000` [m] {stated} (:142)
- choices: none
- randomness: none

### B2-26 CHELSA current onto the 5 km grid: crop, sentinel mask, plausibility check, bilinear projection
- section / script: pl0_collatePredictors.R:144-157. Helpers: functions.R:86-91 (`mask_sentinels`) and functions.R:95-107 (`assert_plausible`).
- inputs: `chelsa_past_stack` (1981–2010, WGS84, native resolution).
- operation: The stack is cropped to `ext(-10, 35, 35, 72)`. In layer `gsp`, values in (1e5, ∞] are reclassified to NA. The script then stops if any layer's maximum exceeds 1e5. Finally it projects to `template_5km` with bilinear interpolation.
- outputs: `chelsa_eu_3035`
- parameters:
  - `europe_ext_wgs84 = ext(-10, 35, 35, 72)` [deg] {stated} (:144)
  - gsp sentinel threshold `= 1e5` [mm] {inferred from MAX_PLAUSIBLE, config.R:71}
  - plausibility bound `= 1e5` {stated, functions.R:95 default}
  - `method = "bilinear"` {stated} (:156)
- choices: The sentinel is masked on the native grid before interpolation {stated}. Only the current climate goes onto the EU grid {stated}.
- randomness: none

### B2-27 Paleo predictors onto the 5 km grid
- section / script: pl0_collatePredictors.R:159-160
- inputs: `paleo_stack` (9 layers, WGS84).
- operation: The stack is cropped to `ext(-10, 35, 35, 72)` and projected bilinearly to `template_5km`. No sentinel mask or plausibility check is applied.
- outputs: `paleo_eu_3035`
- parameters:
  - `method = "bilinear"` {stated} (:160)
- choices: none
- randomness: none

### B2-28 Mask to the domain, fill threshold NAs, write the 5 km EU stack
- section / script: pl0_collatePredictors.R:162-177. Helper: functions.R:109-135 (`fill_threshold_na`).
- inputs: `chelsa_eu_3035`, `paleo_eu_3035`, `mask_polygon`.
- operation: Both stacks are masked to `mask_polygon` and combined. `fill_threshold_na` then reports each layer's non-NA count against the maximum count. In each THRESHOLD_VARS layer (gdd5, gdd10, gst, swe, gsp) it sets NA to 0 wherever every non-threshold layer (all other CHELSA layers and all 9 paleo layers) is non-NA. The stack is then written.
- outputs: `output/predictors_global_5km_EUNorway_EPSG3035.tif` (LZW, tiled; CHELSA current layers + 9 paleo layers; EPSG:3035; 5 km).
- parameters:
  - `THRESHOLD_VARS = gdd5, gdd10, gst, swe, gsp` {inferred, config.R:61}
  - fill value `= 0` {stated, functions.R:130}
- choices: An NA in a threshold layer is read as "the quantity is 0" only where the cell is otherwise fully covered {stated}.
- randomness: none

### B2-29 DTM50 terrain at 250 m (UTM33)
- section / script: pl0_collatePredictors.R:187-203
- inputs: All `.tif` files in `data/DTM50_UTM33_20250613/`. Per the comments these are the Norwegian 50 m DTM in UTM zone 33; the resolution is not checked in code.
- operation: The tiles are mosaicked with terra's `mosaic` default (mean in overlaps). The mosaic is aggregated by factor 5 with `fun="mean"` (na.rm not given, so terra's default applies). Slope in degrees is derived from the aggregated surface with terra's default neighbourhood. The layers are named `elevation` and `slope`.
- outputs: `terrain_stack_utm33`, `dtm_mosaic_utm33` (the extent is used in B2-30).
- parameters:
  - `fact = 5` (50 m → 250 m) {stated (:195); 250 m inferred from the comment that DTM50 is 50 m}
  - `fun = "mean"` {stated} (:195)
  - `unit = "degrees"` {stated} (:199)
- choices: The surface is aggregated before slope is derived, and both steps happen before reprojection {stated}.
- randomness: none

### B2-30 250 m Norway template aligned to the 5 km origin
- section / script: pl0_collatePredictors.R:210-226
- inputs: The extent of `dtm_mosaic_utm33` and the origin of `template_5km`.
- operation: The DTM extent is projected from its CRS to EPSG:3035. Its bounds are snapped outward to multiples of 250 m from the origin (2 000 000, 1 000 000), using floor for the minimums and ceiling for the maximums. An EPSG:3035 template with 250 m cells is built on the snapped extent.
- outputs: `template_250m`, `norway_ext_3035` (unsnapped, used in B2-33).
- parameters:
  - `resolution = 250` [m] {stated} (:226)
  - origin `= (2 000 000, 1 000 000)` {inferred from template_5km, :216-217}
- choices: The 250 m grid nests inside the 5 km grid {stated}.
- randomness: none

### B2-31 AR50 artype 60 cover at 250 m
- section / script: pl0_collatePredictors.R:232-246
- inputs:
  - `output/ar50_250m_land_EPSG3035.tif` (land mask, from an earlier script)
  - `output/ar50_artype_layers/ar50_50m_EPSG3035_artype60.tif` (50 m, EPSG:3035, from an earlier script; its encoding, e.g. 0/1, is not visible here)
- operation: The 50 m layer is aggregated by factor 5 (mean, `na.rm=FALSE`). The result is resampled bilinearly to `template_250m` and masked to the land mask, so cells where the mask is NA become NA. The layer is named `artype_60`. If the input is binary, the value is the fraction of artype-60 cells (inferred).
- outputs: `ar50_250m` (added to the Norway stacks in B2-34) and `output/ar50_250m_cover_EPSG3035.tif` (LZW, tiled).
- parameters:
  - `fact = 5` {stated} (:235)
  - `fun = "mean"`, `na.rm = FALSE` {stated} (:235)
  - `method = "bilinear"` {stated} (:236)
- choices: Any 250 m block containing an NA 50 m cell becomes NA {stated}. Per the comment (:230-231), artype_60 is the label source and is dropped before fitting downstream. It is nonetheless included in the predictor stacks here.
- randomness: none

### B2-32 Terrain projected to the 250 m Norway grid
- section / script: pl0_collatePredictors.R:252-253
- inputs: `terrain_stack_utm33`.
- operation: The terrain stack is projected bilinearly to `template_250m` and masked to the AR50 land mask.
- outputs: `terrain_250m` (`elevation`, `slope`).
- parameters:
  - `method = "bilinear"` {stated} (:252)
- choices: none
- randomness: none

### B2-33 CHELSA (current and ssp370) and paleo projected to the 250 m Norway grid
- section / script: pl0_collatePredictors.R:250-267 (`project_to_norway` :255-260)
- inputs: `chelsa_past_stack`, `chelsa_future_stack` (ssp370), `paleo_stack`.
- operation: `norway_ext_wgs84` is the unsnapped Norway extent in EPSG:3035 projected to EPSG:4326. For each CHELSA stack the script crops to that extent, masks the gsp sentinel (> 1e5 → NA), checks that no layer maximum exceeds 1e5, projects bilinearly to `template_250m` and masks to the land mask. The paleo stack gets the same crop, bilinear projection and land mask, without the sentinel mask or plausibility check.
- outputs: `chelsa_no_current`, `chelsa_no_future`, `paleo_no`.
- parameters:
  - `method = "bilinear"` {stated} (:258, :266)
  - sentinel and plausibility bounds `1e5` {inferred, config.R:71 / functions.R:95}
- choices: none beyond B2-26
- randomness: none

### B2-34 Assemble, fill and write the Norway current and future stacks
- section / script: pl0_collatePredictors.R:271-298
- inputs: The outputs of B2-31, B2-32 and B2-33.
- operation: The layers are combined in the order CHELSA, then `elevation` and `slope`, then `artype_60`, then the 9 paleo layers. This is done once with current climate and once with ssp370 climate, and the script asserts that the two stacks have equal layer counts. `fill_threshold_na` is applied to each stack independently. In the 5 threshold layers it sets NA → 0 where all non-threshold layers, including terrain, artype_60 and paleo, are non-NA.
- outputs:
  - `output/predictors_regional_250m_Norway_current_EPSG3035.tif`
  - `output/predictors_regional_250m_Norway_future_EPSG3035.tif`
  - Both LZW, tiled, EPSG:3035, 250 m.
- parameters:
  - `THRESHOLD_VARS` {inferred, config.R:61}
- choices: The same terrain, land-cover and paleo layers are used in both scenarios {stated}.
- randomness: none

### B2-35 Milder-scenario (ssp126) Norway stack
- section / script: pl0_collatePredictors.R:310-335
- inputs: `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_ssp126_*.tif`, plus `terrain_250m`, `ar50_250m` and `paleo_no`.
- operation: For each scenario in `FUTURE_SCENARIOS` other than ssp370 (only ssp126), the script loads the CHELSA stack. It applies `project_to_norway` and combines the result with the static layers as in B2-34. It applies `fill_threshold_na`, asserts that the layer names are identical to the current stack, and writes the file. It then asserts that for every layer the difference in non-NA count from the ssp370 stack is < 0.1 % of the maximum ssp370 layer count.
- outputs: `output/predictors_regional_250m_Norway_future_ssp126_EPSG3035.tif`.
- parameters:
  - coverage tolerance `= 0.001` (fraction) {stated} (:333)
  - suffix `"_ssp126"` {inferred from `scenario_suffix`, config.R:33}
- choices: Only the CHELSA future climate differs between scenarios {stated}.
- randomness: none

### B2-36 Current vs future coverage comparison {diagnostic}
- section / script: pl0_collatePredictors.R:339-362
- inputs: `predictors_current`, `predictors_future`.
- operation: The script tabulates the per-layer non-NA counts for both stacks and prints them. It prints a warning (it does not stop) if the counts are not equal across layers or differ between the two scenarios. Memory and temp files are then cleaned up (:365-372).
- outputs: console only
- parameters: none
- choices: none
- randomness: none

---

## Possible defects

1. **`timeout = 300` has no effect.** pl0_downloadCHELSA.R:192, :264, :396. Base R `download.file()` has no `timeout` formal argument; extra arguments go into `...`, which is documented as unused. The effective limit is `getOption("timeout")`, which is 60 s by default unless set elsewhere. Large global files, either CHELSA (~GB) or TraCE, can therefore time out. A timed-out partial file with size > 0 passes the check at :201/:273/:405 and is reported as "Saved". Only the B2-06 window read catches it, and only if the truncation falls inside the European window.
2. **Failed downloads are not fatal and not detected later.** pl0_downloadCHELSA.R:185-208 (and equivalents). `download_status` is never inspected. A failed file is deleted and the script continues. The B2-06 integrity check only looks at files that exist, so a missing variable is silent here. It surfaces only in pl0_collatePredictors.R:79 for current vs ssp370, or at :315 (`identical(names)`) for ssp126, late in a long run. If the same variable fails in both current and future, it is dropped silently with no error at all.
3. **The availability test covers only ssp370.** pl0_downloadCHELSA.R:121-138 uses `scenario`, the primary only, but :215 downloads for both SSPs. A variable missing for ssp126 is caught only at pl0_collatePredictors.R:315.
4. **Duplicated paleo slice 0.** pl0_downloadCHELSA.R:301-304: `seq(-140,0,5)` and `seq(0,20,5)` both contain 0, so the vector has 34 entries for 33 unique slices. The effect is harmless because of the skip-if-exists logic, but `paleo_time_slices_hundreds` is wrong as a list.
5. **COMMENT≠CODE: time-slice labels.**
   - pl0_downloadCHELSA.R:292-296 states "-200 = 20 ka", "-120 = 12 ka", "-60 = 6 ka" and also "0000 = 2 ka", "0020 = 0 ka". These are mutually inconsistent. Under the 0 = 2 ka convention, which the code's other comments and pl0_prepareCHELSATraceSeries.R:28 use, −200 = 22 ka, −120 = 14 ka and −60 = 8 ka.
   - :302 comments "16 ka to 3 ka" for `seq(-140, 0)`, but 0 is 2 ka.
   - :350-355 labels slices as calendar years "BCE/CE" (`time*100`). This is a different reference again from b2k.
6. **Unused object `norway_extent`.** pl0_downloadCHELSA.R:44-51 is defined and never used. Downloads are global although the comment implies a Norway box. In the same file, the comment at :15 calls paleo "Optional", but it always runs; the comment at :14 calls 2071-2100 "Near future".
7. **COMMENT≠CODE: TraCE "regional" claim.** pl0_downloadCHELSA.R:453 says paleo TraCE files are regional. The URL path (`.../global/bioclim`) and pl0_prepareCHELSATraceSeries.R:16 say they are global. This is harmless because of the intersect.
8. **Output directory is never created in pl0_prepareCHELSATrace.R.** It writes to `data/CHELSA/paleo_derived` (:201, :309, :447…) but only creates `output/pl0` (:22), which is never used. On a fresh checkout `writeRaster` fails because the directory is created only by pl0_prepareCHELSATraceSeries.R:58, which runs later.
9. **COMMENT≠CODE: ice-free definition.** pl0_prepareCHELSATrace.R:17 and :230 say "glz <= 10 AND orog > 0". The code at :231 is `(glz <= 10 | is.na(glz)) & orog > 0`, which counts NA glz as ice-free.
10. **Years-since-deglaciation convention is off by one interval and saturates.** pl0_prepareCHELSATrace.R:267-286.
    - For a run starting at slice k ≥ 2 the value is `years_bp[k−1]`, the age of the last ice-covered slice, not the age of the first ice-free slice. A cell first ice-free at 10 ka gets 10 500.
    - For k = 1 the value is `years_bp[1]`, the same 16 000 as k = 2. The two most stable classes are therefore indistinguishable in `paleo_years_icefreeland`, and only `n_consecutive` (which is excluded) separates them.
    - The comment at :11 ("Consecutive years as ice-free land") does not match either reading exactly.
11. **Zero fill for non-ice-free cells in "icefree" climate statistics.** pl0_prepareCHELSATrace.R:361-362. Cells that are ice-covered or at or below sea level in the present slice get `paleo_bio01_mean_icefree = 0` and `paleo_bio12_mean_icefree = 0` (and the sums = 0), not NA. A mean temperature of 0 (or 0 K, see 12) is a fabricated value that sits on the same scale as real values. B2-28/B2-34 do not mask these cells: they are masked only by the land mask or country polygon, and those can disagree with TraCE orog.
12. **Temperature unit of TraCE bio01 is probably not converted.** pl0_prepareCHELSATraceSeries.R:28-29 and :87-89 state that TraCE stores temperatures in Kelvin and subtract 273.15. pl0_prepareCHELSATrace.R applies no conversion to bio01. So `paleo_bio01_mean_*` and `paleo_bio01_sum_*` are in a different unit from the series script and from the CHELSA v2.1 bio layers, if that comment is correct. Combined with defect 11, a 0 fill on a Kelvin scale is an extreme outlier. Whether terra applies a scale/offset on read cannot be determined from the code.
13. **"Sum" is not cumulative over time.** pl0_prepareCHELSATrace.R:329-335 and :364/:350. The comments say "cumulative energy/water", but the code sums slice values without multiplying by the 500-year interval. With `na.rm=TRUE`, a sum over a window with NA slices is silently smaller.
14. **Cached intermediates are not invalidated.** pl0_prepareCHELSATrace.R:142-145 (temp crops) and :214-226 (deglaciation rasters) are reused if present, with no check against current thresholds or inputs. A change to `ice_threshold` would not be applied. The same applies to the skip-if-exists checks in pl0_prepareCHELSATraceSeries.R:110 and pl0_prepareEPOCH2.R:46.
15. **pl0_prepareCHELSATrace.R records no settings.** `ice_threshold`, `sea_threshold` and the extent are not passed to `record_settings`, unlike every other script in the slice.
16. **Extents are hard-coded and duplicated instead of coming from config.**
    - `ext(-10,35,35,72)`: pl0_downloadCHELSA.R:437, pl0_prepareCHELSATrace.R:26, pl0_collatePredictors.R:144.
    - `ext(4,32,57,72)`: pl0_downloadCHELSA.R:46, pl0_prepareCHELSATraceSeries.R:44.
    - `ext(3,33,56,73)`: pl0_prepareEPOCH2.R:31, pl0_prepareBaselineOffsets.R:40.
    - The literals `5000` and `250` appear in both `record_settings` (pl0_collatePredictors.R:57-58) and the code (:142, :226) without a shared variable. `series_step_hundreds = 1` (pl0_prepareCHELSATraceSeries.R:54) duplicates the `by = 1` at :41.
17. **EPOCH-2 layer order is assumed.** pl0_prepareEPOCH2.R:56. The layers are labelled `a12000 … a100` purely by position. The NetCDF time coordinate is not read, so a file stored youngest-first would be mislabelled. Only the a100 = 0 check (:74) would partly catch this, and only for `tanom_jja`. The `tanom_jja_se` layers are selected by `grep` on names (:66) and keep file order. `panom_ann` and `tanom_jja_se` get no value checks.
18. **EPOCH-2 north padding may not exist.** pl0_prepareEPOCH2.R:29-31 says the extent is padded by one 1° cell. The grid, per :15, ends at a 71.5 N cell centre, i.e. a 72 N edge, so there is no northern pad beyond 72 N. This is a minor issue that depends on the grid convention.
19. **Berkeley Earth time indexing is assumed.** pl0_prepareBaselineOffsets.R:60 maps layers to months by position from January 1750 and does not read the time variable. The NA check (:69-70) defines "land" from the last selected layer only.
20. **Countries can be silently missing from the EU domain.** pl0_collatePredictors.R:112-127. Natural Earth is pre-filtered to `continent = "europe"`, and no check confirms that all 28 names matched. Cyprus is classified under Asia in Natural Earth, so it is probably dropped silently. In addition, the WGS84 crop `-10…35 E, 35…72 N` (:144) cuts off parts of included countries before masking, e.g. westernmost Ireland at about −10.5 E and southern Crete and Cyprus below 35 N. Those cells become NA with no report beyond the coverage printout.
21. **The ssp126 stack skips the scale/offset check.** pl0_collatePredictors.R:79-106 checks only current vs ssp370. The ssp126 stack at :311 is not checked.
22. **Threshold fill depends on non-climate layers and on each scenario.** functions.R:124 and pl0_collatePredictors.R:277-282. The "all other layers valid" test includes `artype_60`, terrain and paleo layers. Each scenario is filled independently, so the set of cells set to 0 can differ between current, future and ssp126 for reasons unrelated to climate. This is accepted at :327-333 within a 0.1 % tolerance.
23. **artype_60 is in the predictor stacks.** pl0_collatePredictors.R:230-238 and :271-272. The comment says it is the label source and is dropped downstream. Here it is part of the predictor stacks and also enters the `fill_threshold_na` validity test, so the label's NA pattern affects which predictor cells are zero-filled.
24. **AR50 is aggregated, then resampled.** pl0_collatePredictors.R:234-237. The layer is aggregated (fact 5), then bilinearly resampled to `template_250m`. If the aggregated grid is not already aligned to the template, this second interpolation smooths the cover fraction. The alignment cannot be verified from the code. The `mask` call masks only NA cells of the land mask. If that mask encodes non-land as 0, those cells are not masked; the encoding cannot be verified here.
25. **Unused file outputs within this slice.**
    - `paleo_icefree_n_consecutive_*.tif` (written for the record and explicitly excluded, functions.R:61)
    - `trace_series_*_Norway.tif`, `epoch2_*_Norway.tif`, `baseline_offsets_jja_Norway.tif` (consumed only by scripts outside the slice, per the comments)
    - `output/ar50_250m_cover_EPSG3035.tif` (not read here)
26. **Silent directory-creation failure.** pl0_downloadCHELSA.R:24-27 uses non-recursive `dir.create` with warnings suppressed. If `data/` does not exist, the directories are not created and every download fails with only console messages.

## Files read and written

**Read (local):**
- `R/config.R` (sourced by pl0_downloadCHELSA.R:8, pl0_prepareCHELSATraceSeries.R:8, pl0_prepareEPOCH2.R:8, pl0_prepareBaselineOffsets.R:8, pl0_collatePredictors.R:45); `R/functions.R` (pl0_collatePredictors.R:44)
- `output/pipeline_settings.csv` (read and rewritten by `record_settings`, config.R:94-100)
- `data/CHELSA/**/CHELSA_*.tif` (integrity check, pl0_downloadCHELSA.R:439-444)
- `data/CHELSA/paleo/CHELSA_TraCE21k_{bio01,bio12,glz,orog}_*.tif` (pl0_prepareCHELSATrace.R:42-61)
- `data/CHELSA/temp_cropped/<var>_<time>.tif` (pl0_prepareCHELSATrace.R:169)
- `data/CHELSA/paleo_derived/paleo_years_icefreeland_EUextent_EPSG4326.tif`, `.../paleo_icefree_n_consecutive_EUextent_EPSG4326.tif` (if present, pl0_prepareCHELSATrace.R:219-220)
- `data/CHELSA/trace_series_cache/<var>_<t>.tif` (pl0_prepareCHELSATraceSeries.R:79-81, :117)
- `data/CHELSA/paleo_derived/trace_series_<var>_Norway.tif` (checks, pl0_prepareCHELSATraceSeries.R:129)
- `data/EPOCH2/epoch-2.nc`, `data/EPOCH2/epoch-2_uncertainties.nc` (pl0_prepareEPOCH2.R:63-65)
- `data/BerkeleyEarth/Complete_TAVG_LatLong1.nc` (pl0_prepareBaselineOffsets.R:58)
- `data/CHELSA/1981-2010/CHELSA_*.tif`, `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_{ssp370,ssp126}_*.tif` (functions.R:37-46 via pl0_collatePredictors.R:66-67, :311)
- `data/CHELSA/paleo_derived/paleo_*.tif` excluding `*n_consecutive*` (functions.R:57-61 via pl0_collatePredictors.R:68)
- `data/DTM50_UTM33_20250613/*.tif` (pl0_collatePredictors.R:187-191)
- `output/ar50_250m_land_EPSG3035.tif` (pl0_collatePredictors.R:232)
- `output/ar50_artype_layers/ar50_50m_EPSG3035_artype60.tif` (pl0_collatePredictors.R:234)

**Read (remote):**
- `https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim/<var>/1981-2010/...` and `.../2071-2100/GFDL-ESM4/<ssp>/...` (pl0_downloadCHELSA.R)
- `https://os.zhdk.cloud.switch.ch/chelsa01/chelsa_trace21k/global/bioclim/<var>/CHELSA_TraCE21k_<var>_<time>_V.1.0.tif` (pl0_downloadCHELSA.R:331; via /vsicurl/ in pl0_prepareCHELSATraceSeries.R:46, :68-73)
- `https://www.ncei.noaa.gov/pub/data/paleo/pollen/epoch2/{epoch-2.nc, epoch-2_uncertainties.nc}` (pl0_prepareEPOCH2.R:25, :44-48)
- `https://berkeley-earth-temperature.s3.us-west-1.amazonaws.com/Global/Gridded/Complete_TAVG_LatLong1.nc` (pl0_prepareBaselineOffsets.R:31)
- Natural Earth countries via `rnaturalearth::ne_countries` (pl0_collatePredictors.R:112)

**Written:**
- `output/pipeline_settings.csv` (every script except pl0_prepareCHELSATrace.R)
- `data/CHELSA/1981-2010/CHELSA_<var>_1981-2010_V.2.1.tif`
- `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_{ssp370,ssp126}_<var>_2071-2100_V.2.1.tif`
- `data/CHELSA/paleo/CHELSA_TraCE21k_{bio01,bio12,glz,orog}_<time>_V.1.0.tif`
- `data/CHELSA/temp_cropped/<var>_<time>.tif` (deleted at pl0_prepareCHELSATrace.R:512)
- `data/CHELSA/paleo_derived/paleo_years_icefreeland_EUextent_EPSG4326.tif`
- `data/CHELSA/paleo_derived/paleo_icefree_n_consecutive_EUextent_EPSG4326.tif`
- `data/CHELSA/paleo_derived/paleo_{bio01,bio12}_{mean,sum}_{icefree,16ka}_EUextent_EPSG4326.tif` (8 files)
- `data/CHELSA/trace_series_cache/<var>_<t>.tif` (deleted at pl0_prepareCHELSATraceSeries.R:141)
- `data/CHELSA/paleo_derived/trace_series_{bio10,bio12,bio18,bio06}_Norway.tif`
- `data/EPOCH2/epoch-2.nc`, `data/EPOCH2/epoch-2_uncertainties.nc`
- `data/EPOCH2/epoch2_{tanom_jja,panom_ann,tanom_jja_se}_Norway.tif`
- `data/BerkeleyEarth/Complete_TAVG_LatLong1.nc`
- `data/BerkeleyEarth/baseline_offsets_jja_Norway.tif`
- `output/predictors_global_5km_EUNorway_EPSG3035.tif`
- `output/ar50_250m_cover_EPSG3035.tif`
- `output/predictors_regional_250m_Norway_current_EPSG3035.tif`
- `output/predictors_regional_250m_Norway_future_EPSG3035.tif`
- `output/predictors_regional_250m_Norway_future_ssp126_EPSG3035.tif`
- `output/pl0/` (directory only, created at pl0_prepareCHELSATrace.R:22 and unused)

Files opened: pl0_downloadCHELSA.R, pl0_prepareCHELSATrace.R, pl0_prepareCHELSATraceSeries.R, pl0_prepareEPOCH2.R, pl0_prepareBaselineOffsets.R, pl0_collatePredictors.R, config.R, functions.R
