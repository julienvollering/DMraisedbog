# Code spec B5 — pl2 interpretation stage (occupancy, climate history, interpretation, scenario comparison, persistence separation, calibration check)

Conventions: `mf` = `output/pl2/modeling_frame_regional.csv` (produced upstream; columns used include `x`, `y`, `scenario` ∈ {current, future}, `response` ∈ RESPONSE_LEVELS, `dataset` ∈ {NO, EU}, `elevation`, and the predictors). Coordinates `x`, `y` are EPSG:3035 (inferred from `st_as_sf(..., crs = 3035)` at pl2_exploreOccupancy.R:268 and `vect(..., crs = "EPSG:3035")` at pl2_exploreClimateHistory.R:101). Shared constants (config.R): `FUTURE_SCENARIO = "ssp370"` (config.R:21), `FUTURE_GCM = "GFDL-ESM4"` (config.R:22), `MILD_SCENARIO = "ssp126"` (config.R:29), `FUTURE_SCENARIOS = c("ssp370","ssp126")` (config.R:30), `scenario_suffix()` = "" for ssp370, "_ssp126" otherwise (config.R:33), `RESPONSE_LEVELS = c("nonpeat","otherpeat","bog")` (config.R:37), `PARTITION_AXIS = "bio10"` (config.R:45). Every script except pl2_interpret.R calls `record_settings()` (config.R:80-102), which replaces that script's rows in `output/pipeline_settings.csv`.

---

## Script 1: pl2_exploreOccupancy.R

### B5-01 Record occupancy settings
- section / script:   pl2_exploreOccupancy.R:47-64
- inputs:             none (literal constants)
- operation:          Defines the part-1/part-2 constants and writes them into the settings registry via `record_settings()` (config.R:80-102: drop existing rows for this script, append new ones, vectors `;`-joined).
- outputs:            rows in `output/pipeline_settings.csv`
- parameters:
  - `N_TOP_SHIFT = 15` {stated} (pl2_exploreOccupancy.R:48)
  - `TEMP_VAR = "bio10"` {stated} (:52)
  - `TEMP_BREAKS = c(-Inf, 14, 16, 18, Inf)` [°C] {stated} (:53)
  - `MOIST_VAR = "gsp"` {stated} (:54)
  - `MOIST_BREAKS = c(-Inf, 500, 650, Inf)` [mm] {stated} (:55)
- choices:            Temperature axis hard-coded as "bio10" rather than taken from `PARTITION_AXIS` {stated}; fixed breaks rather than quantiles {stated}.
- randomness:         none

### B5-02 Load frame, split current / future, carry Norwegian bog cells forward
- section / script:   pl2_exploreOccupancy.R:68-87
- inputs:             `output/pl2/modeling_frame_regional.csv` (EPSG:3035 cell coordinates, 250 m cells inferred from file names elsewhere); `output/pl2/weights_feature_data_partitioning.csv` filtered to `method == "Balanced Random Forest"` (:69-73)
- operation:          `train` = rows with `scenario == "current"` (NO + EU), `response` made a factor with RESPONSE_LEVELS (:75-77). `future` = all rows with `scenario == "future"` (:78). `future_bog` = (x, y) of current rows with `response == "bog"` AND `dataset == "NO"`, inner-joined to `future` on exact (x, y) (:82-83). Row counts printed (:85-87).
- outputs:            `train`, `future_bog`, `weights`
- parameters:
  - join keys `x`, `y` {stated} (:83)
  - bog subset `dataset == "NO"` {stated} (:82)
- choices:            Future bog cells = same cells (not resample) {stated}; only Norwegian bogs carried to future {stated}; inner join silently drops bog cells without a future row (only total printed) {stated}.
- randomness:         none

### B5-03 Select most strongly shifting predictors
- section / script:   pl2_exploreOccupancy.R:91-103
- inputs:             `weights` (columns `feature`, `median` (VI), `dynamic`, `shift_sd`)
- operation:          Keeps rows with `dynamic == TRUE`, ranks by `abs(shift_sd)` descending, keeps first 15; prints feature, VI (`median`), shift_sd.
- outputs:            `feats` (15 predictor names)
- parameters:
  - `N_TOP_SHIFT = 15` {stated} (:48, :95)
- choices:            Ranking uses `dynamic` flag and absolute mean shift in training SDs (as computed upstream, presumably by `identify_dynamic_predictors`, functions.R:371-382) — not the `material` flag {stated}.
- randomness:         none

### B5-04 Quantiles of current classes vs future bog
- section / script:   pl2_exploreOccupancy.R:105-136
- inputs:             `train` (all current rows, NO+EU), `future_bog`, `feats`
- operation:          Stacks four groups — "current nonpeat", "current otherpeat", "current bog" (all datasets), "future bog" (NO bogs under future climate) — pivots long over `feats`, and computes per feature × group n, 5/25/50/75/95 % quantiles (R default type 7, no `na.rm`). Prints first four features.
- outputs:            `output/pl2/occupancy_quantiles_by_group.csv`; `long` (used by B5-05)
- parameters:
  - quantile levels `0.05, 0.25, 0.5, 0.75, 0.95` {stated} (:123-125)
- choices:            Current classes pool NO and EU rows; future group is NO only {stated}.
- randomness:         none

### B5-05 Box-plots, raw and standardised {diagnostic}
- section / script:   pl2_exploreOccupancy.R:140-179
- inputs:             `long`
- operation:          Raw-unit box-plots faceted by feature (free y, 5 columns). Standardised version: per feature, z = (value − mean of the three current groups pooled) / sd of the three current groups pooled; box-plots with y-limits at the 0.5 % and 99.5 % quantiles of all z.
- outputs:            `output/pl2/occupancy_boxplots.png` (12×7.5 in, 150 dpi), `output/pl2/occupancy_boxplots_z.png` (9×8 in, 150 dpi)
- parameters:
  - z-axis clip `c(0.005, 0.995)` quantiles {stated} (:167)
- choices:            Standardisation on pooled current training distribution (all classes, NO+EU) {stated}.
- randomness:         none

### B5-06 Occupancy grid bio10 × gsp
- section / script:   pl2_exploreOccupancy.R:183-222
- inputs:             `train`, `future_bog`
- operation:          `cut()` (right-closed intervals) of bio10 into "<14" (≤14), "14-16" (14,16], "16-18" (16,18], ">18" (>18) and gsp into "dry <500" (≤500), "mid 500-650" (500,650], "wet >650". For training rows, per temp × moisture band: n_train, n_bog, prevalence = n_bog/n_train, n_bog_EU, n_train_EU. Future bog cells counted per band; pct_future_bog = 100·count/total future bog cells. Left-joined; bands with no future bog get 0.
- outputs:            `output/pl2/occupancy_grid.csv`
- parameters:
  - TEMP_BREAKS, MOIST_BREAKS as B5-01 {stated}
  - interval closure right-closed (`cut` default) {inferred from `cut()` defaults}
- choices:            "Prevalence" is the bog share of the training frame (a designed sample whose class mix was set upstream), not a domain-wide occupancy {inferred}; NA predictor values become an NA band group that is retained {inferred}.
- randomness:         none

### B5-07 Wet-band printout and occupancy heat-map {diagnostic}
- section / script:   pl2_exploreOccupancy.R:224-256
- inputs:             `occupancy`
- operation:          Prints the "wet >650" rows with share of cells from EU; draws a tile plot with prevalence fill and annotated counts.
- outputs:            `output/pl2/occupancy_grid.png` (9×5.5 in, 150 dpi)
- parameters:
  - subtitle literal "1,116 current Norwegian bog cells" {stated} (:250)
- choices:            none
- randomness:         none

### B5-08 Spatial concentration of warm evidence
- section / script:   pl2_exploreOccupancy.R:265-325
- inputs:             `train`
- operation:          Training rows with bio10 > 18 are transformed EPSG:3035 → EPSG:4326; assigned to 1° squares (floor lon, floor lat); counts per square sorted descending with share and cumulative share. Prints n cells, n bog, number of squares, lon/lat range, cumulative share in top 1/3/10 squares, first 8 squares, elevation quantiles (0, 25, 50, 75, 100 %), and a fixed caveat text. Draws a 40-bin 2-D histogram (log10 fill) with bog cells as crosses.
- outputs:            `output/pl2/occupancy_warm_evidence_cells.csv`; `output/pl2/occupancy_warm_evidence_map.png` (8×6 in, 150 dpi) {diagnostic for the plot and prints}
- parameters:
  - warm threshold `> 18` [°C] {stated} (:265)
  - grid size 1° {stated} (:275)
  - `bins = 40` {stated} (:306)
- choices:            Caveat text (Massif Central, Jura, 45-49 N, Norway 58-66 N) is a literal string, not computed {stated}.
- randomness:         none

### B5-09 Robustness grid on bio12
- section / script:   pl2_exploreOccupancy.R:331-348
- inputs:             `train`
- operation:          Same temperature bands; moisture band from bio12 cut at 700 and 1100 mm ("dry <700", "mid 700-1100", "wet >1100"); per cell n_train, n_bog, prevalence rounded to 4 dp. No future counts.
- outputs:            `output/pl2/occupancy_grid_bio12.csv`
- parameters:
  - bio12 breaks `c(-Inf, 700, 1100, Inf)` [mm] {stated} (:336)
- choices:            Breaks not recorded in settings registry {stated}.
- randomness:         none

---

## Script 2: pl2_exploreClimateHistory.R

### B5-10 Record climate-history settings and seed
- section / script:   pl2_exploreClimateHistory.R:42-84
- inputs:             none
- operation:          Defines constants, records them, sets RNG seed.
- outputs:            rows in `output/pipeline_settings.csv`; RNG state
- parameters:
  - `SERIES_DIR = "data/CHELSA/paleo_derived"` {stated} (:42)
  - `T0_GRID = seq(0, 10, by = 0.5)` [ka b2k] (21 values) {stated} (:46)
  - `COVERAGE_THRESHOLD = 0.95` {stated} (:49)
  - `HDR_LEVEL = 0.95` {stated} (:53)
  - `N_BOOT = 200` {stated} (:58)
  - `GCM_DLON = 3.75` [deg], `GCM_DLAT = 3.71` [deg] {stated} (:59-60)
  - `LOW_ELEVATION_FLAG_M = 150` [m] {stated} (:65)
  - `SLICE_AGES = c(0, 2, 4, 6, 8, 10)` [ka] {stated} (:69)
  - seed `20261006` {stated} (:84)
- choices:            COVERAGE_THRESHOLD described as placeholder {stated}.
- randomness:         `set.seed(20261006)` (:84); RNG first consumed at the bootstrap (B5-21).

### B5-11 Map Norwegian bog cells to TraCE pixels
- section / script:   pl2_exploreClimateHistory.R:90-111
- inputs:             `mf` current rows with `response == "bog"`, `dataset == "NO"` (x, y, elevation; EPSG:3035); `data/CHELSA/paleo_derived/trace_series_{bio10,bio12,bio18,bio06}_Norway.tif` (layer names `t<integer>`; grid EPSG:4326 inferred from point projection at :101; ~30 arcsec per comment :118-119)
- operation:          Bog cell coordinates (250 m cell centres) projected to EPSG:4326; each assigned the TraCE raster cell index (`cellFromXY` on the bio10 series). Pixels = distinct cell indices with n_cells and mean elevation (no `na.rm`); pixel-centre lon/lat from `xyFromCell`. Time vector `times` parsed from layer names; `ages_ka = (20 − times)/10`.
- outputs:            `pixels` (pixel, n_cells, elevation, lon, lat), `pix_xy`, `ages_ka`
- parameters:
  - age conversion `ages_ka = (20 - t)/10` [ka b2k] {stated} (:99)
- choices:            Unit of analysis = TraCE/CHELSA ~1 km pixel, not the 250 m cell {stated}; pixel elevation = unweighted mean of member bog-cell elevations {stated}.
- randomness:         none

### B5-12 Extract climate at pixels, drop incomplete, assign GCM cells
- section / script:   pl2_exploreClimateHistory.R:116-157
- inputs:             TraCE series (B5-11); CHELSA native stacks via `chelsa_native_stack()` (functions.R:34-53): current = `data/CHELSA/1981-2010/CHELSA_*.tif`, future = `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_<ssp>_*.tif` for ssp370 and ssp126; `data/CHELSA/paleo_derived/paleo_years_icefreeland_EUextent_EPSG4326.tif`
- operation:          TraCE series values extracted by pixel index → matrix pixels × slices (time ascending) per variable. CHELSA bio10, bio12, bio18, bio06 extracted at pixel centres (`method = "simple"`) for current and each future scenario (no sentinel masking; these vars are not sentinel vars). Deglaciation age `icefree_ka` = ice-free years / 1000 (simple extract). Pixels with any NA across all TraCE slices, CHELSA current, both futures and icefree_ka are dropped (count printed). Adds `low_elevation = elevation < 150` (flag only) and `gcm_cell = paste(floor((lon + 1.875)/3.75), floor(lat/3.71))`.
- outputs:            filtered `pixels`, `trace_mat`, `current`, `future` (list by ssp), `n_pix`; printed counts per gcm_cell and icefree quantiles (0, 5, 50, 95, 100 %)
- parameters:
  - extraction `method = "simple"` {stated} (:123, :133)
  - GCM grid: lon offset by half cell, lat not offset {stated} (:143-146)
  - low-elevation flag `< 150 m` {stated} (:142)
- choices:            Regular 3.75° × 3.71° grid as an approximation of CCSM3 T31 (Gaussian latitudes not reproduced) {stated}; low-elevation pixels flagged, not dropped {stated}.
- randomness:         none

### B5-13 TraCE last slice vs CHELSA 1981-2010 offset check
- section / script:   pl2_exploreClimateHistory.R:167-180
- inputs:             `trace_mat`, `current`
- operation:          For each of bio10, bio12, bio18, bio06: d = TraCE last slice − CHELSA current, r = ratio; median, 5 % and 95 % quantile of d, median of r across pixels.
- outputs:            `output/pl2/climatehistory_offset.csv` (not used further in the script) {diagnostic}
- parameters:         last slice index = `length(times)` {inferred} (:167)
- choices:            none
- randomness:         none

### B5-14 Simulated HTM anomaly
- section / script:   pl2_exploreClimateHistory.R:184-194, 232-241
- inputs:             `trace_mat` (bio10, bio06), `ages_ka`; EPOCH-2 `tanom_jja` (B5-15)
- operation:          HTM slices = 6 ≤ age ≤ 8 ka. Per pixel: max over HTM slices − last slice, and mean over HTM slices − last slice; median over pixels, for bio10 and bio06. Written; then a row for EPOCH-2 `tanom_jja` (median of per-pixel max and per-pixel mean over EPOCH-2 slices with 6 ≤ age ≤ 8 ka; anomaly vs EPOCH-2's own present, no D offset) is appended and the file is re-written.
- outputs:            `output/pl2/climatehistory_htm_anomaly.csv` (final version with 3 rows) {diagnostic: not used further in the script}
- parameters:
  - HTM window `6 ≤ age_ka ≤ 8` [ka] {stated} (:184, :233)
- choices:            none
- randomness:         none

### B5-15 Baseline offsets and EPOCH-2 extraction
- section / script:   pl2_exploreClimateHistory.R:212-230
- inputs:             `data/BerkeleyEarth/baseline_offsets_jja_Norway.tif` (columns used: `D_trace`, `D_epoch2` [°C]); `data/EPOCH2/epoch2_{tanom_jja,panom_ann,tanom_jja_se}_Norway.tif` (layer names `a<years>`)
- operation:          Bilinear extraction at pixel centres of Berkeley Earth offsets and EPOCH-2 anomalies (pixels × EPOCH-2 slices); `epoch2_ages_ka` = layer-name years / 1000. Stops if any NA in offsets, tanom_jja or panom_ann (not checked for tanom_jja_se). Prints median [range] of offsets.
- outputs:            `offsets`, `epoch2`, `epoch2_ages_ka`; `output/pl2/climatehistory_baseline_offsets.csv` (pixel + offsets)
- parameters:
  - extraction `method = "bilinear"` {stated} (:213, :219)
- choices:            Bilinear here vs simple for TraCE/CHELSA {stated}.
- randomness:         none

### B5-16 Build experienced-climate histories (delta, epoch2, raw)
- section / script:   pl2_exploreClimateHistory.R:243-260
- inputs:             `trace_mat`, `current`, `offsets`, `epoch2`
- operation:          **delta** (TraCE, 101 centennial slices per comment, ages `ages_ka`): for bio10: CHELSA_current + (slice − last slice) − D_trace; bio06: CHELSA_current + (slice − last slice) (no offset); bio12, bio18: CHELSA_current × (slice / last slice). **epoch2** (ages `epoch2_ages_ka`): bio10 = CHELSA_current − D_epoch2 + tanom_jja; bio12 = max(CHELSA_current + 365·panom_ann, 1) [mm/yr]; no bio18/bio06. **raw**: TraCE values unchanged (all four vars).
- outputs:            `history` list (delta, epoch2, raw), each with variable matrices pixels × slices and `ages`
- parameters:
  - D offset applied to bio10 only {stated} (:247)
  - precipitation ratio delta for TraCE {stated} (:249)
  - EPOCH-2 precip conversion `× 365` and floor `1` [mm/yr] {stated} (:256)
- choices:            No precipitation offset {stated}; EPOCH-2 not interpolated between slices {stated in comment, consistent with code}; delta's youngest slice equals CHELSA current − D_trace for bio10 {inferred}.
- randomness:         none

### B5-17 Write series and future values
- section / script:   pl2_exploreClimateHistory.R:264-283
- inputs:             `history` (delta, epoch2), `pixels`, `future`
- operation:          Long table per record (delta, epoch2) × pixel × slice with bio10, bio12 and (epoch2 only) bio10_se; keeps rows with age ≤ icefree_ka or age = youngest slice. Future table per scenario × pixel with bio10, bio12.
- outputs:            `output/pl2/climatehistory_series.csv`, `output/pl2/climatehistory_future.csv`
- parameters:         none beyond B5-16
- choices:            Comment (:263) says "Delta version ... only" but code writes delta AND epoch2 — COMMENT≠CODE.
- randomness:         none

### B5-18 Containment definitions (coverage function)
- section / script:   pl2_exploreClimateHistory.R:289-375
- inputs:             a history version, a future scenario, axis pair (tvar, mvar), t0, per-pixel weights `w`
- operation:          Window per pixel = slices with age ≤ min(t0, icefree_ka), plus the youngest slice always (:289-292). **Def 1** "own past": exceedance = future tvar − max(tvar over window); inside if ≤ 0. **Def 1b** "not drier": def 1 AND future mvar ≥ min(mvar over window). **Def 2** "pooled hull": all (tvar, mvar) window points of pixels with w > 0 pooled; convex hull (`chull`); future point inside if all edge cross products share sign within tolerance 1e-9·max|cross| (:298-313). **Def 3** "pooled density" (optional): weighted 2-D Gaussian KDE; axes divided by SD of CHELSA-current bio10 and bio12 at the bog pixels; per-axis bandwidth = `MASS::bandwidth.nrd`/4; 120 × 120 grid spanning min/max of points and futures ± 3 bw; each window point weighted w_i / (number of window slices of pixel i), normalised to sum 1; density threshold = density (at nearest node) of the experienced point where cumulative weight sorted by ascending density first reaches 1 − 0.95; future inside if density at its nearest node ≥ threshold (:318-336). Coverage = `weighted.mean(inside, w)` over pixels. `coverage_exceedance` = unweighted share with def-1 exceedance ≤ 0 on one temperature axis (:373-375).
- outputs:            functions used by B5-19 to B5-25
- parameters:
  - `HDR_LEVEL = 0.95` {stated} (:53, :319)
  - `n_grid = 120` {stated} (:319)
  - bandwidth divisor `4` {stated} (:325)
  - grid padding `3 * bw` {stated} (:326-327)
  - hull tolerance `1e-9 * max(abs(cr))` {stated} (:311)
  - standardisation `std = c(sd(current$bio10), sd(current$bio12))` {stated} (:318)
- choices:            Def 1/1b one-sided (moisture: only "not drier") {stated}; HDR read at nearest grid node {stated}; hull unweighted, coverage weighted {stated}; hull returns all FALSE if < 3 hull vertices {stated}.
- randomness:         none

### B5-19 Coverage curves over t0
- section / script:   pl2_exploreClimateHistory.R:379-397
- inputs:             `history`, `future`
- operation:          Grid of scenario (ssp370, ssp126) × version (delta, epoch2, raw) × axes (primary = bio10×bio12; bio18 = bio10×bio18) × t0 (21 values), keeping combinations where the version contains both axes (epoch2: primary only). For each, `coverage()` with w = 1 and all four definitions.
- outputs:            `curves` (scenario, version, axes, t0, definition, coverage)
- parameters:
  - `AXES` = primary c("bio10","bio12"), bio18 c("bio10","bio18") {stated} (:379-382)
- choices:            For the bio18 axis pair def 3 still standardises the second axis by sd(bio12) (:318) — the KDE is scale-equivariant, so this has no effect on the result {inferred}.
- randomness:         none

### B5-20 Winter (bio06) exceedance curves
- section / script:   pl2_exploreClimateHistory.R:399-407
- inputs:             `history` (delta, raw), `future`
- operation:          For scenario × version ∈ {delta, raw} × t0: share of pixels whose future bio06 ≤ max bio06 over the window; labelled axes "bio06", definition "1 own past". Appended to `curves`.
- outputs:            `curves` (extended)
- parameters:         none new
- choices:            bio06 delta carries no D offset {stated, :247}.
- randomness:         none

### B5-21 Bootstrap by GCM cell
- section / script:   pl2_exploreClimateHistory.R:415-432
- inputs:             `pixels$gcm_cell`, `history` (delta, epoch2), `future`
- operation:          200 bootstrap draws: sample the distinct GCM cells with replacement (as many as there are cells); pixel weight = number of times its cell was drawn. The same 200 weight vectors are used for every combination of version ∈ {delta, epoch2} × scenario × t0, primary axes (bio10, bio12), definitions 1, 1b, 2 only (`dens = FALSE`). Per combination × definition: 5 % and 95 % quantile of bootstrap coverage → `lo`, `hi`. Left-joined to `curves` (others NA).
- outputs:            `output/pl2/climatehistory_coverage.csv` (curves with lo/hi)
- parameters:
  - `N_BOOT = 200` {stated} (:58)
  - interval quantiles `0.05`, `0.95` (90 %) {stated} (:429)
- choices:            Comment (:413) says "Primary axes, delta version only" but code bootstraps delta AND epoch2 — COMMENT≠CODE. Cluster bootstrap at approximate GCM-cell level {stated}.
- randomness:         `sample(cells, replace = TRUE)` (:417) under seed 20261006 (:84).

### B5-22 Reference: coverage by today's pooled NO+EU bog climate
- section / script:   pl2_exploreClimateHistory.R:440-454
- inputs:             `mf` current rows with `response == "bog"` (NO + EU, 250 m frame values of bio10, bio12); `future` pixel values
- operation:          Per scenario: share of future bog pixels inside the convex hull (def 2) and inside the 95 % HDR (def 3, equal weights) of the pooled current bog (bio10, bio12) points.
- outputs:            `output/pl2/climatehistory_reference.csv`
- parameters:         as B5-18
- choices:            Reference read from the 250 m frame, not pixels {stated}.
- randomness:         none

### B5-23 t*
- section / script:   pl2_exploreClimateHistory.R:458-470
- inputs:             `curves`
- operation:          For definitions 1, 1b, 2 per scenario × version × axes: coverage at t0 = 0, at t0 = 10, and t* = smallest t0 with coverage ≥ 0.95 (NA if never).
- outputs:            `output/pl2/climatehistory_tstar.csv`
- parameters:
  - `COVERAGE_THRESHOLD = 0.95` {stated} (:49)
- choices:            Header (:31-32) says t* defined on definitions 1 and 2; code also computes it for 1b {stated}.
- randomness:         none

### B5-24 Headline printout {diagnostic}
- section / script:   pl2_exploreClimateHistory.R:472-478
- inputs:             `curves`
- operation:          Prints coverage for delta and epoch2, primary axes, at t0 ∈ SLICE_AGES, wide by t0 (lo/hi dropped by `id_cols`).
- outputs:            console only
- parameters:         `SLICE_AGES` {stated} (:69)
- choices:            none
- randomness:         none

### B5-25 Per-pixel exceedance
- section / script:   pl2_exploreClimateHistory.R:482-496
- inputs:             `future`, `history` (delta, epoch2, raw), `pixels`
- operation:          For every scenario × t0 and pixel: future bio10 − max bio10 over window, for delta, epoch2 and raw records; joined to pixel attributes (n_cells, elevation, lon, lat, icefree_ka, low_elevation, gcm_cell).
- outputs:            `output/pl2/climatehistory_pixels.csv`
- parameters:         none new
- choices:            none
- randomness:         none

### B5-26 Climate-history figures {diagnostic}
- section / script:   pl2_exploreClimateHistory.R:500-612
- inputs:             `curves`, `reference`, `history$delta`, `future`, `pixel_out`
- operation:          (a) coverage vs t0 for primary axes with bootstrap ribbons, threshold line, dotted reference lines; (b) delta bio10 trajectories per pixel within age ≤ icefree_ka (no youngest-slice exception), 5-95 % band, future 5/50/95 % per scenario; (c) bio10 × bio12 at nearest TraCE slice to 0, 2, 4, 6, 8 ka for pixels with icefree_ka ≥ age, vs future; (d) map of ssp370 delta exceedance at t0 = 0, 6, 10.
- outputs:            `output/pl2/climatehistory_coverage.png`, `climatehistory_trajectories.png`, `climatehistory_slices.png`, `climatehistory_exceedance_map.png`
- parameters:         colours for exactly two scenarios (:500) {stated}
- choices:            Coverage-plot subtitle says "Bands: 90% GCM-cell bootstrap (delta)" while ribbons are also drawn for epoch2 {stated}.
- randomness:         none

---

## Script 3: pl2_interpret.R

### B5-27 Load Lyngstad polygons and primary predictions
- section / script:   pl2_interpret.R:29-50
- inputs:             `data/DMraisedbog.gpkg`, layer `lyngstad-MTYPE_A`; `output/pl2/rf_local_pred_brf.tif`
- operation:          Polygons transformed to EPSG:3035. Prediction raster must have exactly the 6 layers `current_{nonpeat,otherpeat,bog}`, `future_{nonpeat,otherpeat,bog}` (future = ssp370) in that order (stop otherwise).
- outputs:            `lyngstad_proj`, `lyngstad_vect`, `pred_rasters`
- parameters:         CRS EPSG:3035 {stated} (:37)
- choices:            none
- randomness:         none

### B5-28 Polygon zonal means, argmax classes, P(bog) change
- section / script:   pl2_interpret.R:56-104
- inputs:             `pred_rasters`, `lyngstad_vect`
- operation:          `terra::extract(..., fun = mean, na.rm = TRUE)`: unweighted mean of each layer over cells whose centres fall in each polygon (terra default). Polygons with any NA counted and printed. Argmax over the three current / three future mean probabilities (`max.col`, ties → first in RESPONSE_LEVELS order); `change_bog = future_bog − current_bog`; `transition = "<current> -> <future>"` (NA if either class NA).
- outputs:            `change` (per polygon)
- parameters:
  - ties `ties.method = "first"` {stated} (:77)
- choices:            Polygon class = argmax of mean probabilities (not majority of cell classes) {stated}; equal cell weights, centre-in-polygon {inferred from terra defaults}.
- randomness:         none

### B5-29 Write polygon prediction layer
- section / script:   pl2_interpret.R:108-117
- inputs:             `lyngstad_proj`, `change`
- operation:          Column-binds change attributes onto polygons by row order.
- outputs:            `output/pl2/lyngstad_predictions.gpkg`, layer `brf` (overwritten)
- parameters:         none
- choices:            Row-order alignment of extract output and polygons {inferred}.
- randomness:         none

### B5-30 Transition table
- section / script:   pl2_interpret.R:121-137
- inputs:             `change`
- operation:          Prints current × future class table (with NA); counts per transition among classified polygons with `prop = n / n_classified` (4 dp).
- outputs:            `output/pl2/lyngstad_transitions.csv`
- parameters:         none
- choices:            none
- randomness:         none

### B5-31 P(bog) change summary and histogram {diagnostic}
- section / script:   pl2_interpret.R:139-160
- inputs:             `change`
- operation:          Prints n, means of current/future P(bog), mean, 5 %, median, 95 % of change, share declining; histogram with 40 breaks (to the default device).
- outputs:            console / default graphics device
- parameters:         `breaks = 40` {stated} (:156)
- choices:            none
- randomness:         none

---

## Script 4: pl2_compareScenarios.R

### B5-32 Load both prediction files, common cells, argmax
- section / script:   pl2_compareScenarios.R:35-82
- inputs:             `output/pl2/rf_local_pred_brf.tif` (current_*, future_*), `output/pl2/rf_local_pred_brf_ssp126.tif` (future_ssp126_*); stacks `output/pl2/scenario_current.tif`, `scenario_future.tif`, `scenario_future_ssp126.tif`; reliability `output/pl2/reliability_current.tif`, `reliability_future.tif`, `reliability_future_ssp126.tif`
- operation:          Settings recorded. `assert_fresher` (functions.R:12-24) stops if the ssp126 prediction file is older than `scenario_future_ssp126.tif`. Both rasters combined; all 9 prefixed probability layers must be present. Cells with a complete set of values across all layers are kept (`ok`); cell area = product of resolution / 1e6. Argmax class (ties → first) and P(bog) per scenario.
- outputs:            `P`, `ok`, `cell_km2`, `cls` (per scenario), `pbog` (per scenario)
- parameters:
  - `HARSH = "ssp370"`, `MILD = "ssp126"`, `AXIS = "bio10"` {inferred from config.R:21,29,45}
  - `cell_km2 = 0.0625` [km²] {inferred: 250 m × 250 m resolution in EPSG:3035 metres}
- choices:            Argmax = operating point {stated}; only the mild prediction file is freshness-checked {stated}.
- randomness:         none

### B5-33 bio10 at present-day predicted bog
- section / script:   pl2_compareScenarios.R:88-106
- inputs:             `bio10` layer of each scenario stack, `[ok]`-indexed (assumes same grid/cell order as the prediction raster)
- operation:          `bog_now` = current argmax == bog. Per scenario: median bio10 over domain, median at bog_now cells, median of per-cell shift (scenario − current) over domain and at bog_now cells.
- outputs:            `output/pl2/scenario_comparison_climate.csv`
- parameters:         none new
- choices:            Present-day bog defined as predicted (argmax), not mapped {stated}.
- randomness:         none

### B5-34 Area by class
- section / script:   pl2_compareScenarios.R:110-129
- inputs:             `cls`, `P`
- operation:          Per scenario and class: argmax area = cell count × cell_km2; expected area = Σ P(class) × cell_km2; percent change of each vs current.
- outputs:            `output/pl2/scenario_comparison_area.csv`
- parameters:         none new
- choices:            none
- randomness:         none

### B5-35 Transitions per scenario
- section / script:   pl2_compareScenarios.R:133-141
- inputs:             `cls`
- operation:          For ssp126 and ssp370: counts of (current class → scenario class) cells and km²; zero-count combinations absent (`count` default).
- outputs:            `output/pl2/scenario_comparison_transitions.csv`
- parameters:         none
- choices:            none
- randomness:         none

### B5-36 Cell persistence of present-day bog, with AOA share
- section / script:   pl2_compareScenarios.R:145-180
- inputs:             `cls`, layer `aoa` of each reliability raster (`== 1` → inside), `[ok]`-indexed
- operation:          Each cell classified "bog under both" / "bog under ssp126 only" / "bog under ssp370 only" / "bog under neither" from argmax under the two futures. Among `bog_now` cells, per class: cells, km², % inside AOA under ssp126 and under ssp370 (NA ignored), % of present bog.
- outputs:            `output/pl2/scenario_comparison_persistence_cells.csv` (read by B5-59)
- parameters:         AOA test `aoa == 1` {stated} (:163)
- choices:            Comment (:161-162) says "A bog cell is only counted as reliably persistent if the model is inside its applicability area there"; code only reports % inside AOA, no cell is excluded or recounted — COMMENT≠CODE.
- randomness:         none

### B5-37 Polygon classes under three climates
- section / script:   pl2_compareScenarios.R:184-226
- inputs:             Lyngstad polygons (`data/DMraisedbog.gpkg`, `lyngstad-MTYPE_A`, EPSG:3035); the 9 probability layers; bio10 from each scenario stack
- operation:          Polygon mean (cell-centre, unweighted, `na.rm = TRUE`) of each probability layer; argmax per scenario; polygon-mean bio10 per scenario. Polygons with NA class in any scenario removed.
- outputs:            `output/pl2/scenario_comparison_polygons.csv` (ID = row in layer; class_*, pbog_*, bio10_*) (read by B5-40)
- parameters:         none new
- choices:            Same polygon summarisation as pl2_interpret.R {stated}. Number of removed polygons not reported (only remaining n printed at :237).
- randomness:         none

### B5-38 Polygon persistence table and change summary
- section / script:   pl2_compareScenarios.R:228-249
- inputs:             `poly`
- operation:          Persistence class (as B5-36) for every classified polygon, crossed with "bog today"/"not bog today"; per group: n polygons, mean P(bog) current/mild/harsh. Separately over all classified polygons: n, mean change of P(bog) under each scenario, share declining.
- outputs:            `output/pl2/scenario_comparison_persistence_polygons.csv`, `output/pl2/scenario_comparison_polygon_change.csv`
- parameters:         none
- choices:            Change summary covers all classified polygons, not only bog-today ones {stated}.
- randomness:         none

### B5-39 Persistence map {diagnostic}
- section / script:   pl2_compareScenarios.R:255-276
- inputs:             `cell_persist`, `bog_now`, `ok`
- operation:          Categorical raster (codes 1-4 at bog_now cells, NA elsewhere) with colour table; PNG.
- outputs:            `output/pl2/scenario_comparison_persistence.png` (1100×1100 px, 120 dpi)
- parameters:         none
- choices:            none
- randomness:         none

---

## Script 5: pl2_persistenceSeparation.R

### B5-40 Polygons predicted bog today; groups
- section / script:   pl2_persistenceSeparation.R:37-70
- inputs:             `output/pl2/scenario_comparison_polygons.csv`; Lyngstad polygons (EPSG:3035)
- operation:          Settings recorded. Keeps polygons with `class_current == "bog"`, sorted by ID; group = "persist" if `class_mild == "bog"`, "lost" if `class_mild == "nonpeat"`, else "otherpeat". Polygon geometries subset to these IDs.
- outputs:            `poly`, `lyngstad` subset
- parameters:
  - `MILD = "ssp126"` {inferred from config.R:29}
  - `BLOCK_KM = c(20, 50, 100, 200)` [km] {stated} (:40)
  - `SEP_NTREE = 500` {stated} (:41)
  - `NN_PERMUTATIONS = 2000` {stated} (:42)
- choices:            Only the mild scenario is analysed {stated}; "otherpeat" polygons excluded from comparisons (B5-42 onward) {stated}.
- randomness:         none

### B5-41 Polygon-mean predictors and change
- section / script:   pl2_persistenceSeparation.R:72-98
- inputs:             `output/pl2/di_ruler_production.rds` (`predictor_names`, `metric_names` = dynamic predictors, `weights`); `output/pl2/scenario_current.tif`, `output/pl2/scenario_future_ssp126.tif`
- operation:          Cell values (cell-centre in polygon) of all predictors extracted for each polygon from both stacks; cell order must match. Cells with any NA predictor in either stack are dropped. Polygon means (equal cell weight) per stack; `pdel` = future − current for dynamic predictors (static columns stay future values). `y` = persist (TRUE) vs lost (FALSE) for polygons in those two groups.
- outputs:            `pnow`, `pfut`, `pdel`, `two`, `y`; `STATIC = PRED \ DYN`
- parameters:         none new
- choices:            Equal-weight polygon mean {stated}; NA-cell drop is unreported {stated}.
- randomness:         none

### B5-42 Per-predictor standardised differences and AUC
- section / script:   pl2_persistenceSeparation.R:104-143
- inputs:             `pnow` (all predictors), `pfut` (dynamic), `pdel` (dynamic), `y`
- operation:          For each variable: mean persist, mean lost, SMD = (mean_persist − mean_lost)/√((var_p + var_l)/2), AUC by Mann-Whitney rank formula (average ranks, persist as positive). Adds VI weight from ruler and |AUC − 0.5|; sorted by the latter. Dot plot of SMD for variables with any |AUC − 0.5| > 0.25 (plot not saved) {diagnostic for the plot}.
- outputs:            `output/pl2/persistence_univariate.csv`
- parameters:         plot filter `auc_dist > 0.25` {stated} (:133)
- choices:            Pooled SD as unweighted mean of group variances {stated}.
- randomness:         none

### B5-43 Nearest-neighbour label test
- section / script:   pl2_persistenceSeparation.R:149-167
- inputs:             polygon centroids (EPSG:3035 m) of persist/lost polygons, `y`
- operation:          Euclidean NN of each polygon; observed share with same group as NN; 2000 label permutations; p = share of permutations ≥ observed (no +1 correction); share of persist polygons whose NN is persist; median NN distance (km).
- outputs:            `output/pl2/persistence_nearest_neighbour.csv`
- parameters:
  - `NN_PERMUTATIONS = 2000` {stated} (:42)
  - seed `1` {stated} (:154)
- choices:            One-sided test {stated}.
- randomness:         `sample(y)` permutations under `set.seed(1)` (:154-158).

### B5-44 Spatial blocks
- section / script:   pl2_persistenceSeparation.R:173-177
- inputs:             centroids of persist/lost polygons
- operation:          Complete-linkage hierarchical clustering on Euclidean centroid distances; `cutree` at heights 20, 50, 100, 200 km (×1000 m) → block ids. Counts per block size × block × y.
- outputs:            `blocks`; `output/pl2/persistence_blocks.csv`
- parameters:         `BLOCK_KM` {stated} (:40); method `"complete"` {stated} (:173)
- choices:            Block = complete-linkage cluster (max intra-block centroid distance ≤ cut height) {inferred from hclust semantics}.
- randomness:         none

### B5-45 Leave-block-out random-forest separability
- section / script:   pl2_persistenceSeparation.R:179-215
- inputs:             predictor sets: `gdd10_only` (current gdd10), `static` (current static), `current_climate` (current dynamic), `future_climate` (future dynamic), `climate_change` (dynamic deltas, prefixed `d_`), `static_plus_future` (future stack, all predictors), `static_plus_current` (current, all); `y`, `blocks`
- operation:          For each set × block size: for each block, fit `randomForestSRC::rfsrc(y ~ .)` on the other blocks with 500 trees, class-balancing case weights `make.wt(y_train)` and `seed = -1`, predict P(TRUE) on the held-out block; AUC (Mann-Whitney) over all pooled out-of-block predictions. Results table printed wide; line plot (not saved) {diagnostic for print/plot}.
- outputs:            `output/pl2/persistence_separability.csv` (set, n_var, block_km, n_blocks, block_cv_auc)
- parameters:
  - `ntree = 500` {stated} (:41, :192)
  - `seed = -1` {stated} (:193)
  - other rfsrc settings package defaults (mtry, nodesize, bootstrap) {inferred}
- choices:            gdd10 hard-coded as reference set {stated}; balanced case weights {stated}; AUC pooled across folds rather than per fold {stated}.
- randomness:         rfsrc bootstrap/split randomness fixed by `seed = -1` for every fit (:193).

### B5-46 gdd10 now vs future scatter {diagnostic}
- section / script:   pl2_persistenceSeparation.R:219-225
- inputs:             `poly$group`, `pnow$gdd10`, `pfut$gdd10`
- operation:          Scatter of polygon-mean gdd10 current vs ssp126 coloured by group (all three groups); not saved.
- outputs:            default device only
- parameters:         none
- choices:            none
- randomness:         none

---

## Script 6: pl2_calibrationCheck.R

### B5-47 Settings and probability matrices
- section / script:   pl2_calibrationCheck.R:53-127
- inputs:             `output/pl2/rf_local_pred_brf.tif`, `output/pl2/rf_local_pred_brf_ssp126.tif`
- operation:          Constants recorded. Cells with complete values across all layers (`ok`); per scenario a cells × 3 matrix of balanced probabilities; `row_of_cell` maps raster cell → matrix row. Argmax helper (ties → first).
- outputs:            `P` (current, ssp370, ssp126), `row_of_cell`, `cell_km2`
- parameters:
  - `OTHERPEAT_MIN = 0.5` {stated} (:53)
  - `NONPEAT_MAX = 0.1` {stated} (:54)
  - `REF_PERCENTILE = 0.10` {stated} (:59)
  - `ODDS_RETAINED = 0.5` {stated} (:60)
  - `SWEEP = c(0.5, 0.6, 0.7, 0.8, 0.9, 0.95)` {stated} (:63)
  - `REL_BREAKS = seq(0, 1, by = 0.1)` {stated} (:66)
  - `PERSIST_CUTS = seq(0.30, 0.70, by = 0.05)` {stated} (:70)
  - `REF_NTREE = 13000` {stated} (:75)
  - `REF_SEED = -4242` {stated} (:76)
  - `DIAG_NTREE = 200` {stated} (:77)
  - `cell_km2` = 0.0625 km² {inferred, as B5-32}
- choices:            none
- randomness:         none

### B5-48 Production OOB and training frame
- section / script:   pl2_calibrationCheck.R:131-151
- inputs:             `mf` current rows; `output/pl2/model_production_brf.rds`
- operation:          Production OOB class probabilities (`predicted.oob`) taken; checks row count and response identity with `mf`. Training frame = current rows minus `scenario`, `x`, `y`, `dataset`; response factor; predictor set must equal the model's `xvar.names`.
- outputs:            `oob_prod`, `train_df`
- parameters:         none
- choices:            Fit population = all current rows (NO + EU) {stated}.
- randomness:         none

### B5-49 Diagnostic fit: OOB rate per row
- section / script:   pl2_calibrationCheck.R:153-171, 184-195
- inputs:             `train_df`
- operation:          `rfsrc(response ~ ., ntree = 200, case.wt = make.wt(response), sampsize = make.size(response), membership = TRUE, seed = -4243)`; per row share of trees with in-bag count 0. Per class: n, mean and min OOB rate, mean × 1000 ("production"), mean × 13000 ("reference").
- outputs:            `oob_rate`, `oob_trees`; later `output/pl2/calibration_oob_trees.csv` (written :471)
- parameters:
  - `ntree = 200` {stated} (:77)
  - seed `REF_SEED - 1 = -4243` {inferred} (:168)
  - production tree count `1000` {stated} (:190)
  - sampling type: rfsrc default (swor) {inferred from package default; not passed in code}
- choices:            Equal-class weights and class-balanced sample sizes {stated}.
- randomness:         rfsrc seed −4243.

### B5-50 Reference (sidecar) fit OOB probabilities
- section / script:   pl2_calibrationCheck.R:173-182
- inputs:             `train_df`
- operation:          Same rfsrc recipe with 13,000 trees, seed −4242, `forest = FALSE`; OOB class probabilities kept; must have no NA.
- outputs:            `oob` (rows = `mf` current rows)
- parameters:         `ntree = 13000`, `seed = -4242` {stated} (:75-76)
- choices:            Reference fit used only for OOB values at training cells; projection remains production forest {stated}.
- randomness:         rfsrc seed −4242.

### B5-51 OOB substitution at Norwegian training cells
- section / script:   pl2_calibrationCheck.R:197-209
- inputs:             `mf` rows with `dataset == "NO"`, prediction grid
- operation:          NO training rows mapped to prediction cells (checks: no NA, no duplicates, centre match < 1e-6 m, each cell has a prediction row). `P_cur_oob` = current projection with reference-fit OOB probabilities substituted at those cells.
- outputs:            `P_cur_oob`, `train_cell`, `train_row`, `no_rows`
- parameters:         centre tolerance `1e-6` {stated} (:202)
- choices:            Future matrices never substituted {stated}.
- randomness:         none

### B5-52 Footprint population and mapped class
- section / script:   pl2_calibrationCheck.R:217-256
- inputs:             `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv`, `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (layer `artype_60`), `output/pl0/landuse_screen_250m.tif`
- operation:          Footprint = presence (mapped_bog TRUE) ∪ absence coordinates; cells must be non-NA and unique. artype_60 extracted; mapped class: bog if presence; else "unlabelled" if artype_60 NA; "otherpeat" if ≥ 0.5; "nonpeat" if < 0.1; else "mixed". Footprint cells without a prediction removed (count printed). `screened` = `landuse_screen_keep()` (functions.R:266-296): keep if cropland+builtup ≤ 50 % and water+nodata ≤ 50 %, both non-NA.
- outputs:            `fp` (x, y, mapped_bog, cell, row, artype_60, mapped, screened)
- parameters:
  - `OTHERPEAT_MIN = 0.5`, `NONPEAT_MAX = 0.1` {stated} (:53-54)
  - `LANDUSE_MAX_HUMAN_PCT = 50`, `LANDUSE_MAX_NONLAND_PCT = 50` [%] {stated} (functions.R:256-257)
- choices:            Unscreened footprint is the main population {stated}.
- randomness:         none

### B5-53 A. Commission inside the footprint
- section / script:   pl2_calibrationCheck.R:260-321
- inputs:             `fp`, `P_cur_oob` ("oob"), `P$current` ("projection")
- operation:          For population ∈ {footprint, footprint screened} × probabilities ∈ {oob, projection}: score rules (i) argmax == bog, (ii) area-matched cut = n_mapped-th largest P(bog), call if ≥ cut, (iii) P(bog) ≥ each SWEEP value. Score: n cells, n mapped bog, prevalence, n called, TP, recall, precision, commission = 1 − precision, called/mapped ratio, called cells on otherpeat / nonpeat / mixed / unlabelled.
- outputs:            `output/pl2/calibration_footprint.csv`
- parameters:         `SWEEP` {stated} (:63)
- choices:            Area-matched cut with `>=` (ties can call more than n_mapped) {inferred}.
- randomness:         none

### B5-54 B. Prior shift (calibrated P(bog))
- section / script:   pl2_calibrationCheck.R:329-374
- inputs:             `fp$mapped`, `P_cur_oob`
- operation:          prior_bog = mapped-bog cells / all footprint cells (with prediction); non-bog remainder split nonpeat:otherpeat by counts of cells labelled nonpeat and otherpeat. `calibrate(M)` = rowwise renormalised M × prior. Distribution summaries (n, mean, 0/5/10/25/50/75/90/95/100 %, share > 0.5) of balanced and calibrated P(bog) at mapped-bog and argmax-bog (OOB) cells, and calibrated over the whole footprint.
- outputs:            `prior`, `calibrate()`, `pcal_fp`; `output/pl2/calibration_prior_shift.csv`
- parameters:         quantiles `qs` {stated} (:347)
- choices:            Mixed and unlabelled cells count in the denominator of prior_bog but not in the nonpeat:otherpeat ratio {stated}; implicit training prior 1/3 per class {stated in comment :340}.
- randomness:         none

### B5-55 Reliability bins
- section / script:   pl2_calibrationCheck.R:380-426
- inputs:             balanced OOB P(bog), calibrated P(bog), mapped bog flag (footprint)
- operation:          Bins of balanced P(bog) [0,0.1], (0.1,0.2] … (0.9,1]; per bin n, n_bog, mean balanced, mean calibrated, observed share, 95 % Wilson interval (z = 1.96). Log-log plot of observed vs mean calibrated for bins with n_bog > 0.
- outputs:            `output/pl2/calibration_reliability_bins.csv`; `output/pl2/calibration_reliability.png` {diagnostic for the PNG}
- parameters:
  - `REL_BREAKS` {stated} (:66); `z = 1.96` {stated} (:380); plot floor `1e-6` {stated} (:407)
- choices:            Binning on balanced, comparison on calibrated {stated}.
- randomness:         none

### B5-56 C. Reference thresholds at mapped bog
- section / script:   pl2_calibrationCheck.R:431-472
- inputs:             balanced OOB P(bog) and calibrated P(bog) at mapped-bog footprint cells; production OOB
- operation:          `pbal_p` = 10th percentile (type 7) of balanced OOB P(bog); `pbal_min` = minimum; `pcal_median` = median calibrated P(bog). Comparison table: same quantiles (0, 5, 10, 25, 50 %) and share == 1 using reference-fit OOB vs production-fit OOB (each substituted at NO training cells, projection elsewhere), with OOB trees per bog row = bog mean OOB rate × ntree.
- outputs:            `ref`; `output/pl2/calibration_reference.csv`, `output/pl2/calibration_oob_trees.csv`
- parameters:
  - `REF_PERCENTILE = 0.10` {stated} (:59)
  - production ntree `1000` {stated} (:467)
- choices:            "OOB" reference is OOB only at mapped bogs that are training rows; projection elsewhere {stated}.
- randomness:         none

### B5-57 Loss criteria per population and scenario
- section / script:   pl2_calibrationCheck.R:475-518
- inputs:             `P`, `P_cur_oob`, `ref`, `prior`
- operation:          Criteria (TRUE = still suitable): argmax == bog; balanced P(bog) ≥ pbal_p; balanced P(bog) ≥ pbal_min; calibrated odds ≥ 0.5 × odds(pcal_median). Populations: mapped bog cells in footprint (current values = OOB-substituted) and argmax-bog-today cells over Norway (on the current projection). For each population × scenario (current, ssp370, ssp126): n, suitable cells, km², %. Per-cell flags stored.
- outputs:            `criteria_tbl`, `flags`
- parameters:         `ODDS_RETAINED = 0.5` {stated} (:60)
- choices:            argmax-bog population defined on the projection to match pl2_compareScenarios.R {stated}.
- randomness:         none

### B5-58 Expected bog area, balanced and calibrated
- section / script:   pl2_calibrationCheck.R:523-540
- inputs:             `P_cur_oob` (current), `P` (futures)
- operation:          Norway-wide Σ P(bog) × cell_km2 and Σ calibrated P(bog) × cell_km2 per scenario; bound with B5-57.
- outputs:            `output/pl2/scenario_comparison_criteria.csv`
- parameters:         none new
- choices:            Current expected area uses OOB-substituted probabilities (differs from B5-34's projection-only expected area) {stated}; footprint prior applied to whole domain {stated}.
- randomness:         none

### B5-59 Consistency check against pl2_compareScenarios.R {diagnostic}
- section / script:   pl2_calibrationCheck.R:544-557
- inputs:             `output/pl2/scenario_comparison_persistence_cells.csv`, `criteria_tbl`
- operation:          For each future scenario, prints cells "bog under both" + "bog under <s> only" from the earlier file next to the class-flip count here. No assertion.
- outputs:            console only
- parameters:         none
- choices:            none
- randomness:         none

### B5-60 Criterion agreement
- section / script:   pl2_calibrationCheck.R:561-578
- inputs:             `flags`
- operation:          For each population × future scenario: cell counts per combination of (flip, p10, cal) TRUE/FALSE, km².
- outputs:            `output/pl2/scenario_comparison_criteria_agreement.csv`
- parameters:         none
- choices:            The "reference minimum" criterion left out {stated}.
- randomness:         none

### B5-61 Persistence sweep over cuts
- section / script:   pl2_calibrationCheck.R:583-606
- inputs:             populations, `values_for()`
- operation:          For each population × scenario: share of cells with balanced P(bog) ≥ each cut in 0.30, 0.35, …, 0.70 and ≥ pbal_p (flagged reference); max P(bog).
- outputs:            `output/pl2/scenario_comparison_criteria_sweep.csv`
- parameters:         `PERSIST_CUTS` {stated} (:70)
- choices:            none
- randomness:         none

---

## Possible defects

1. **COMMENT≠CODE — AOA "counted only if inside"** (pl2_compareScenarios.R:161-162 vs :166-177): comment says a bog cell is only counted as reliably persistent if inside the AOA; the code only reports the % inside AOA per persistence class and counts all cells regardless.
2. **COMMENT≠CODE — bootstrap scope** (pl2_exploreClimateHistory.R:413 vs :421): comment says "delta version only"; code bootstraps both `delta` and `epoch2`. The figure subtitle (:522) also says "(delta)" while bands are drawn for epoch2 rows too.
3. **COMMENT≠CODE — series output** (pl2_exploreClimateHistory.R:263 vs :264): comment says delta version only; code writes delta and epoch2.
4. **COMMENT≠CODE (minor) — t\* definitions** (pl2_exploreClimateHistory.R:31-32 vs :459): header says t* is defined on definitions 1 and 2 only; code also computes it for 1b.
5. **COMMENT≠CODE (minor) — shifting predictors** (pl2_exploreOccupancy.R:20-24 vs :48, :92): header speaks of the "17 materially shifting" predictors; code takes the top 15 by |shift_sd| among `dynamic` predictors (not `material`). The figure subtitle (:149) asserts "(all temperature-like)" regardless of what is selected.
6. **Hard-coded count in figure** (pl2_exploreOccupancy.R:250): "1,116 current Norwegian bog cells" is a literal; it is wrong as soon as `nrow(future_bog)` changes.
7. **Hard-coded values that should come from config / constants**:
   - `TEMP_VAR <- "bio10"` (pl2_exploreOccupancy.R:52) duplicates `PARTITION_AXIS` (config.R:45).
   - Warm threshold `> 18` (pl2_exploreOccupancy.R:265) duplicates the last finite element of `TEMP_BREAKS`; band labels (:187, :190, :334) are typed separately from the breaks.
   - bio12 breaks 700 / 1100 (pl2_exploreOccupancy.R:336) are not recorded with `record_settings`.
   - `OTHERPEAT_MIN`/`NONPEAT_MAX` (pl2_calibrationCheck.R:53-54) are said to have to match pl0_labelNorwayBlock.R but are re-typed rather than shared via config.R.
   - Production tree count `1000` (pl2_calibrationCheck.R:190, :467) is hard-coded instead of read from the loaded model (`model$ntree`) before it is removed.
   - Scenario colour vector of length 2 (pl2_exploreClimateHistory.R:500) assumes exactly two scenarios.
   - gdd10 as reference predictor set (pl2_persistenceSeparation.R:180, :219) is hard-coded, not derived from the univariate table.
8. **Silent data loss**:
   - pl2_persistenceSeparation.R:85-87: cells with any NA predictor in either stack are dropped without a count; a polygon that loses all cells would only surface through the `stopifnot` at :95.
   - pl2_compareScenarios.R:220-221: polygons with NA class in any scenario are dropped; the number dropped is not printed.
   - pl2_exploreOccupancy.R:83: inner join drops current NO bog cells with no exact (x, y) match in the future frame; only the remaining count is printed, not the loss.
   - pl2_exploreClimateHistory.R:102-106: bog cells falling outside the TraCE raster get `pixel = NA` and are merged into a single NA "pixel", later dropped by `ok` (:136) and counted as one pixel, not by cell count.
9. **Unchecked grid alignment** (pl2_compareScenarios.R:90, :163): scenario-stack bio10 and reliability `aoa` values are indexed with the `ok` mask of the prediction raster without checking that the rasters share extent/resolution/cell order. If they differ, values are silently misaligned.
10. **Freshness check incomplete** (pl2_compareScenarios.R:67): only the ssp126 prediction file is checked against its stack; the primary prediction file and reliability rasters are not checked. pl2_calibrationCheck.R and pl2_interpret.R make no freshness checks.
11. **Consistency check not enforced** (pl2_calibrationCheck.R:547-557): the class-flip reproduction of pl2_compareScenarios.R is printed but not asserted.
12. **Output never used**: `pbog` (pl2_compareScenarios.R:82) is computed and never used; `aoa[["current"]]` (:164) is read and never used; the first write of `climatehistory_htm_anomaly.csv` (pl2_exploreClimateHistory.R:194) is overwritten at :241; `climatehistory_offset.csv` (:180) is only a check. Plots in pl2_persistenceSeparation.R (:131-143, :210-215, :219-225) and the histogram in pl2_interpret.R (:154-160) are not saved to file.
13. **Ineffective standardisation in KDE** (pl2_exploreClimateHistory.R:318-327): axes are divided by `std` but bandwidths are then derived from the rescaled data (`bandwidth.nrd`), so the rescaling cancels out. For the bio18 axis pair the second axis is divided by sd(bio12), which is harmless only because of this cancellation.
14. **Missing NA handling**: `quantile()`/`median()`/`mean()` without `na.rm` (pl2_exploreOccupancy.R:122-125, :293; pl2_exploreClimateHistory.R:106; pl2_compareScenarios.R:98-101) will error or return NA if any predictor/elevation is NA; `in_hdr` (pl2_exploreClimateHistory.R:319-336) does not filter non-finite reference points (unlike `in_hull`), relevant for `ref_bogs` (:448). EPOCH-2 `tanom_jja_se` is not NA-checked (:223).
15. **Possible division by zero** (pl2_exploreClimateHistory.R:249): precipitation ratio `m / m[, last]` gives Inf/NaN if a pixel's last-slice TraCE precipitation is 0.
16. **Leave-block-out edge case** (pl2_persistenceSeparation.R:188-197): at the largest block size, a block can contain all polygons, or a training set can lack one class; neither is guarded. Out-of-block predictions are pooled into a single AUC.
17. **Permutation p-value without +1 correction** (pl2_persistenceSeparation.R:162): can return exactly 0.
18. **"Prevalence" from a designed sample** (pl2_exploreOccupancy.R:198-207, :331-344): bog share is computed on the training frame, whose class mix was set upstream by stratified absence sampling. The value reflects the sampling design and should not be read as observed occupancy.
19. **Floating-point cut values** (pl2_calibrationCheck.R:70, :593): `seq(0.30, 0.70, by = 0.05)` produces non-exact values used in `>=` comparisons; borderline cells may be classified differently than the printed rounded cut suggests.
20. **Seeds**: all stochastic steps are seeded (pl2_exploreClimateHistory.R:84; pl2_persistenceSeparation.R:154, :193; pl2_calibrationCheck.R:168, :174). No missing seed found. Note that pl2_persistenceSeparation.R uses the same `seed = -1` for every fold/set fit.
21. **No settings record in pl2_interpret.R** (whole file): unlike the other scripts, it does not call `record_settings()`.

## Files read and written

**Read (inputs):**
- `output/pl2/modeling_frame_regional.csv` (pl2_exploreOccupancy.R:68; pl2_exploreClimateHistory.R:90; pl2_calibrationCheck.R:131)
- `output/pl2/weights_feature_data_partitioning.csv` (pl2_exploreOccupancy.R:69-72)
- `data/CHELSA/paleo_derived/trace_series_{bio10,bio12,bio18,bio06}_Norway.tif` (pl2_exploreClimateHistory.R:95-97)
- `data/CHELSA/1981-2010/CHELSA_*.tif` and `data/CHELSA/2071-2100/CHELSA_gfdl-esm4_{ssp370,ssp126}_*.tif` (via functions.R:34-53; pl2_exploreClimateHistory.R:121-129)
- `data/CHELSA/paleo_derived/paleo_years_icefreeland_EUextent_EPSG4326.tif` (pl2_exploreClimateHistory.R:132)
- `data/BerkeleyEarth/baseline_offsets_jja_Norway.tif` (pl2_exploreClimateHistory.R:212)
- `data/EPOCH2/epoch2_{tanom_jja,panom_ann,tanom_jja_se}_Norway.tif` (pl2_exploreClimateHistory.R:215-221)
- `data/DMraisedbog.gpkg`, layer `lyngstad-MTYPE_A` (pl2_interpret.R:30; pl2_compareScenarios.R:184; pl2_persistenceSeparation.R:67)
- `output/pl2/rf_local_pred_brf.tif` (pl2_interpret.R:42; pl2_compareScenarios.R:63-68; pl2_calibrationCheck.R:105)
- `output/pl2/rf_local_pred_brf_ssp126.tif` (pl2_compareScenarios.R:65; pl2_calibrationCheck.R:106)
- `output/pl2/scenario_current.tif`, `output/pl2/scenario_future.tif`, `output/pl2/scenario_future_ssp126.tif` (pl2_compareScenarios.R:40-44, :67, :93, :203; pl2_persistenceSeparation.R:82-83 (current and ssp126 only))
- `output/pl2/reliability_current.tif`, `output/pl2/reliability_future.tif`, `output/pl2/reliability_future_ssp126.tif` (pl2_compareScenarios.R:45-49, :164)
- `output/pl2/scenario_comparison_polygons.csv` (pl2_persistenceSeparation.R:57)
- `output/pl2/di_ruler_production.rds` (pl2_persistenceSeparation.R:72)
- `output/pl2/model_production_brf.rds` (pl2_calibrationCheck.R:133)
- `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv` (pl2_calibrationCheck.R:217-218)
- `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (pl2_calibrationCheck.R:226)
- `output/pl0/landuse_screen_250m.tif` (via functions.R:251, :274; pl2_calibrationCheck.R:253)
- `output/pl2/scenario_comparison_persistence_cells.csv` (pl2_calibrationCheck.R:544)
- `output/pipeline_settings.csv` (read-then-rewrite by `record_settings`, config.R:94-95)

**Written (outputs):**
- `output/pipeline_settings.csv` (config.R:100; called from all scripts except pl2_interpret.R)
- pl2_exploreOccupancy.R: `output/pl2/occupancy_quantiles_by_group.csv` (:136), `occupancy_boxplots.png` (:155), `occupancy_boxplots_z.png` (:179), `occupancy_grid.csv` (:222), `occupancy_grid.png` (:256), `occupancy_warm_evidence_map.png` (:323), `occupancy_warm_evidence_cells.csv` (:325), `occupancy_grid_bio12.csv` (:348)
- pl2_exploreClimateHistory.R: `output/pl2/climatehistory_offset.csv` (:180), `climatehistory_htm_anomaly.csv` (:194, overwritten :241), `climatehistory_baseline_offsets.csv` (:226-230), `climatehistory_series.csv` (:278), `climatehistory_future.csv` (:283), `climatehistory_coverage.csv` (:433), `climatehistory_reference.csv` (:454), `climatehistory_tstar.csv` (:470), `climatehistory_pixels.csv` (:496), `climatehistory_coverage.png` (:530), `climatehistory_trajectories.png` (:564), `climatehistory_slices.png` (:593), `climatehistory_exceedance_map.png` (:612)
- pl2_interpret.R: `output/pl2/lyngstad_predictions.gpkg` layer `brf` (:110-116), `output/pl2/lyngstad_transitions.csv` (:137)
- pl2_compareScenarios.R: `output/pl2/scenario_comparison_climate.csv` (:106), `scenario_comparison_area.csv` (:129), `scenario_comparison_transitions.csv` (:141), `scenario_comparison_persistence_cells.csv` (:180), `scenario_comparison_polygons.csv` (:226), `scenario_comparison_persistence_polygons.csv` (:239), `scenario_comparison_polygon_change.csv` (:249), `scenario_comparison_persistence.png` (:270)
- pl2_persistenceSeparation.R: `output/pl2/persistence_univariate.csv` (:129), `persistence_nearest_neighbour.csv` (:166), `persistence_blocks.csv` (:177), `persistence_separability.csv` (:206)
- pl2_calibrationCheck.R: `output/pl2/calibration_footprint.csv` (:321), `calibration_prior_shift.csv` (:374), `calibration_reliability_bins.csv` (:405), `calibration_reliability.png` (:426), `calibration_oob_trees.csv` (:471), `calibration_reference.csv` (:472), `scenario_comparison_criteria.csv` (:540), `scenario_comparison_criteria_agreement.csv` (:578), `scenario_comparison_criteria_sweep.csv` (:606)

Files opened: config.R, functions.R, pl2_exploreOccupancy.R, pl2_exploreClimateHistory.R, pl2_interpret.R, pl2_compareScenarios.R, pl2_persistenceSeparation.R, pl2_calibrationCheck.R
