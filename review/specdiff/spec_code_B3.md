# Code spec B3 — EU domain, EPM labels, EU terrain, EU presences / exclusion mask, EU absence draw

Scripts (run order): `pl0_buildEUdomain.R` → `pl0_buildEPMmask.R` → `pl0_buildEUterrain.R` → `pl0_collateEuropeanRaisedBog.R` → `pl0_sampleEUabsences.R`. Helpers: `functions.R` (sourced as `R/functions.R`), `config.R` (sourced as `R/config.R`).

All CRS references are EPSG:3035 (ETRS89-LAEA) unless stated otherwise.

---

## pl0_buildEUdomain.R

### B3-01 5 km reference grid and stack extent
- section / script:   pl0_buildEUdomain.R:30-45
- inputs:             `output/predictors_global_5km_EUNorway_EPSG3035.tif` (multi-layer predictor stack, 5 km, EPSG:3035; produced upstream)
- operation:          Reads the 5 km stack and asserts its CRS code is 3035. Builds a rectangle polygon (`stack_extent`) from the raster's xmin/xmax/ymin/ymax.
- outputs:            `grid_5km` (used in B3-05 and B3-06), `stack_extent` polygon (used in B3-05)
- parameters:
  - crs_3035 = "EPSG:3035" {stated} (l.30)
  - grid resolution = 5 km {inferred from file name}
- choices:            domain bounded by the full bounding box of the 5 km stack, not by its non-NA footprint {stated}
- randomness:         none

### B3-02 Mire region IV
- section / script:   pl0_buildEUdomain.R:49-64
- inputs:             `data/Tanneberger/mire_region_general/mire_region_general.shp` (World Mollweide, no EPSG code)
- operation:          Asserts the layer has no EPSG code and that its proj4string contains `proj=moll`. Keeps features with `region == "IV"`, transforms to EPSG:3035, `st_make_valid`, and unions to one geometry.
- outputs:            `region_iv` (single geometry)
- parameters:
  - region = "IV" {stated} (l.61)
- choices:            mire region IV of the Tanneberger general mire-region map as outer envelope {stated}
- randomness:         none

### B3-03 Country polygons, EU-27 and Norway
- section / script:   pl0_buildEUdomain.R:68-90
- inputs:             `data/ne_50m_admin_0_countries/ne_50m_admin_0_countries.shp` (Natural Earth 1:50m admin-0)
- operation:          Reads countries, transforms to EPSG:3035, `st_make_valid`. Asserts all 27 EU codes exist in `ADM0_A3`. Unions the EU-27 polygons (`eu27`) and separately the Norway polygon (`norway`, `ADM0_A3 == "NOR"`).
- outputs:            `countries`, `eu27`, `norway`
- parameters:
  - eu27_iso3 = AUT, BEL, BGR, HRV, CYP, CZE, DNK, EST, FIN, FRA, DEU, GRC, HUN, IRL, ITA, LVA, LTU, LUX, MLT, NLD, POL, PRT, ROU, SVK, SVN, ESP, SWE (27 codes) {stated} (l.77-81)
  - country key = ADM0_A3 (not ISO_A2/ISO_A3) {stated} (l.75-85)
- choices:            Natural Earth 1:50m generalised outlines as country boundaries {stated}
- randomness:         none

### B3-04 EPM2025 country coverage (from file names)
- section / script:   pl0_buildEUdomain.R:99-122
- inputs:             file listing of `data/EPM2025/Tegetmeyer_etal_EPM2025_geodata_/EPM2025_raster` (files matching `tif.zip$`); `countries` (B3-03)
- operation:          Takes the first three characters of each EPM raster filename as an ISO3 code, recodes `NDL` → `NLD`, sorts. Asserts codes are unique and all present in `countries$ADM0_A3`. Coverage = union of the Natural Earth polygons of those countries (country outline, not the raster footprint). Prints the number of EPM countries and the EU-27 states without EPM coverage.
- outputs:            `epm_iso3` (used in B3-07), `epm_coverage` polygon (used in B3-05, saved in B3-09)
- parameters:
  - filename pattern = "tif.zip$" {stated} (l.100)
  - ISO3 = substr(filename, 1, 3) {stated} (l.104)
  - recode NDL = "NLD" {stated} (l.105)
- choices:            EPM coverage is a country-level property: a country counts as covered if any raster file exists for it {stated}
- randomness:         none

### B3-05 Domain construction and Norway subtraction
- section / script:   pl0_buildEUdomain.R:126-145
- inputs:             `region_iv` (B3-02), `eu27`, `norway` (B3-03), `epm_coverage` (B3-04), `stack_extent` (B3-01)
- operation:          Domain = region IV ∩ EU-27 ∩ EPM coverage ∩ stack bounding box, then `st_make_valid`. Norway is then removed with `st_difference`, and the area before and after is printed. The difference is only reported; nothing asserts that it is zero (see defects). Wrapped as `domain_sf` with `domain_id = 1`.
- outputs:            `domain_sf` (EPSG:3035 polygon; saved in B3-09 as `EU_domain`)
- parameters:
  - area unit conversion /1e6 → km² {stated} (l.133, 136)
- choices:            sequence of intersections (region IV, EU-27, EPM coverage, stack bbox) then subtraction of Norway {stated}
- randomness:         none

### B3-06 Domain climate-envelope diagnostics {diagnostic}
- section / script:   pl0_buildEUdomain.R:158-221
- inputs:             `domain_sf`; `grid_5km` layer 1 and layer `bio10`; `output/predictors_regional_250m_Norway_current_EPSG3035.tif` and `..._future_EPSG3035.tif` (layer `bio10`, 250 m)
- operation:          Rasterises the domain onto the 5 km grid with `touches = TRUE` and takes the domain's bio10 values. Takes all non-NA Norway current and future bio10 values at 250 m. Sets `warm_threshold` to the maximum Norway current bio10. Builds a table with: domain area, cell count, min/median/q95/q99/max of bio10 for the domain and for Norway current and future, the threshold, the count of domain cells above it, the % of Norway future cells inside the domain's bio10 range, and the % of Norway future cells above the domain's q99. The table is printed and written to CSV.
- outputs:            `output/pl0/eu_domain_summary.csv` (none of the later scripts here read it; `pl0_sampleEUabsences.R` explicitly takes its threshold from elsewhere, l.106-116)
- parameters:
  - rasterize touches = TRUE {stated} (l.160)
  - quantiles = 0, 0.5, 0.95, 0.99, 1 {stated} (l.187)
  - warm_threshold = max(Norway current bio10, 250 m regional grid) {inferred from l.184}
- choices:            "touches" rule for the 5 km diagnostic; Norway envelope from the full 250 m regional stack (not the survey footprint) {stated}
- randomness:         none

### B3-07 Domain area by country
- section / script:   pl0_buildEUdomain.R:224-239
- inputs:             `countries` filtered to `epm_iso3`; `domain_sf`
- operation:          Intersects the EPM-country polygons with the (unbuffered) domain, computes the area in km², sums it per `ADM0_A3`, keeps countries with area > 50 km², and sorts in descending order.
- outputs:            `output/pl0/eu_domain_area_by_country.csv`. Not just a diagnostic: its `ADM0_A3` column sets which EPM vector layers are burned into the exclusion mask (B3-28).
- parameters:
  - min country area = 50 km² {stated} (l.232)
- choices:            the country list is computed against the unbuffered domain, with a 50 km² cut-off {stated}
- randomness:         none

### B3-08 Domain map {diagnostic}
- section / script:   pl0_buildEUdomain.R:243-256
- inputs:             `countries` cropped to the 5 km grid bbox, `domain_sf`
- operation:          Builds a ggplot map of the domain over the countries. The plot is not assigned to a variable or saved with `ggsave`. At top level it is auto-printed to the active device (for example Rplots.pdf under Rscript).
- outputs:            none written explicitly
- parameters:         fill "#2c7fb8", alpha 0.7 {stated} (l.250)
- choices:            —
- randomness:         none

### B3-09 Save domain and EPM coverage
- section / script:   pl0_buildEUdomain.R:260-275
- inputs:             `domain_sf`, `epm_coverage`
- operation:          Writes the layers `EU_domain` and `EPM_coverage` (EPSG:3035) into `data/DMraisedbog.gpkg`, overwriting each layer (`append = FALSE`).
- outputs:            `data/DMraisedbog.gpkg` layer `EU_domain` (read by B3-10, B3-16, B3-20, B3-34); layer `EPM_coverage` (not read by any script in this slice)
- parameters:         —
- choices:            —
- randomness:         none

---

## pl0_buildEPMmask.R

### B3-10 Buffered domain and per-country cutlines
- section / script:   pl0_buildEPMmask.R:43-94
- inputs:             `data/DMraisedbog.gpkg` layer `EU_domain` (EPSG:3035, asserted l.57); Natural Earth 50m countries (→ EPSG:3035); EPM raster file list (`tif.zip$`)
- operation:          Buffers the domain by 5,000 m. Builds an ISO3→file lookup from the first three filename characters (NDL→NLD). Cutlines = each EPM country except NOR, intersected with the buffered domain, made valid, keeping pieces with area > 1 km². These are written to a GeoPackage, and a work list of (iso3, file, area_km2) is made in descending area order.
- outputs:            `output/pl0/epm_parts/cutlines.gpkg` layer `cut`; `cutlines` sf (also used for coverage in B3-14); `work` table
- parameters:
  - target_res = 250 m {stated} (l.46)
  - buffer_m = 5000 m {stated} (l.47)
  - min cutline area = 1 km² {stated} (l.85)
  - excluded country = "NOR" {stated} (l.81)
  - force_rebuild = FALSE {stated} (l.50)
- choices:            work over the 5 km-buffered domain; Norway excluded even inside the buffer; any EPM country (not only EU-27) whose territory reaches the buffer is included {stated / inferred from l.81 filtering only on `epm_lookup$iso3`}
- randomness:         none

### B3-11 Per-country warp of EPM map_cat to 250 m
- section / script:   pl0_buildEPMmask.R:98-159
- inputs:             each country's zipped GeoTIFF `/vsizip/<dir>/<file>/<file without .zip>` (EPM2025 map_cat, 1-arcsec lon/lat according to the comments); cutlines (B3-10)
- operation:          Reads the source band's NoData value from `gdalinfo` text (regex `NoData Value=[-0-9.]+`) and stops if it is NA or equals 1 or 2. Runs `gdalwarp` to EPSG:3035 at 250 m with target-aligned pixels (`-tap`), mode resampling over the raw codes with the source NoData ignored (`-srcnodata None`), `-dstnodata 255`, output Byte. The country's own cutline is applied (`-cwhere ADM0_A3='<iso3>'`) with `-crop_to_cutline`. The result is read back, 255 is set as NA, and cells equal to the country's NoData code are relabelled 0. Saved as INT1U. A part that already exists on disk is reused without rebuilding.
- outputs:            `output/pl0/epm_parts/<ISO3>_map_cat_250m.tif` per country; `parts` vector
- parameters:
  - -t_srs = EPSG:3035 {stated} (l.131)
  - -tr = 250 250, -tap {stated} (l.132)
  - -r = mode {stated} (l.133)
  - -srcnodata None, -dstnodata 255, -ot Byte {stated} (l.134)
  - NAflag = 255 {stated} (l.147)
  - nodata code → 0 {stated} (l.148)
  - class codes: 0 = no peatland (non-peat), 1 = peat dominated (other-peat), 2 = peat in soil mosaic (excluded) {stated in comments l.6-8; codes used at l.168}
- choices:            majority (mode) aggregation over raw codes, with NoData relabelled to 0 after the warp; per-country cutlines so a neighbouring country's bounding-box background cannot overwrite real data; Byte output type (silently clamps out-of-range codes such as Int8 −128 → 0) {stated}
- randomness:         none

### B3-12 Class-set assertion on parts
- section / script:   pl0_buildEPMmask.R:166-174
- inputs:             all part rasters (cached or new)
- operation:          Computes `freq()` of each part and stops if any value is outside {0, 1, 2}.
- outputs:            none (guard)
- parameters:         allowed codes = 0, 1, 2 {stated} (l.168)
- choices:            —
- randomness:         none

### B3-13 Merge to common 250 m grid
- section / script:   pl0_buildEPMmask.R:178-179
- inputs:             parts (B3-11)
- operation:          Runs `terra::merge` on a SpatRasterCollection of the parts in work order (descending country area). Where parts overlap (border cells), the first non-NA value wins, so the larger country takes precedence.
- outputs:            `map_cat_250m` (named `map_cat`)
- parameters:         merge order = descending cutline area {inferred from l.93, 159, 178}
- choices:            precedence at borders by list order {inferred}
- randomness:         none

### B3-14 Coverage mask and NA → 0 fill (rule 9)
- section / script:   pl0_buildEPMmask.R:186-206
- inputs:             `cutlines` (B3-10), `map_cat_250m`
- operation:          Rasterises the union of all cutlines onto the merged grid with `touches = TRUE` (`coverage_250m` = 1 or NA). Sets `map_cat` to 0 wherever it is NA and coverage is 1, then masks `map_cat` to coverage. Writes both rasters as INT1U.
- outputs:            `output/pl0/epm_map_cat_250m.tif` (0/1/2, NA outside coverage). This is the shared 250 m EU grid, used by B3-16, B3-20 and B3-34. Also `output/pl0/epm_coverage_250m.tif` (not read by any script in this slice).
- parameters:
  - rasterize touches = TRUE {stated} (l.191)
  - fill value = 0 {stated} (l.194)
- choices:            inside coverage, NA means "no peatland" (0); outside coverage, NA means unknown and is excluded. With `touches`, border and coastal cells only partly inside a cutline also become covered and are filled with 0 {stated / inferred}
- randomness:         none

### B3-15 EPM class summary and plot {diagnostic}
- section / script:   pl0_buildEPMmask.R:210-231
- inputs:             `map_cat_250m`
- operation:          Writes a frequency table per class (cells, km² = cells × (res/1000)², share) and plots the raster.
- outputs:            `output/pl0/epm_map_cat_summary.csv`; plot to the active device
- parameters:         —
- choices:            —
- randomness:         none

---

## pl0_buildEUterrain.R

### B3-16 Chunk layout
- section / script:   pl0_buildEUterrain.R:28-73
- inputs:             `output/pl0/epm_map_cat_250m.tif` (as target grid); `EU_domain` layer
- operation:          Lays a 100 km grid of chunks over the domain bbox, with origins at floor(bbox min / 100 km) × 100 km. Keeps the chunks whose square intersects the unbuffered domain. Each chunk gets the id `x%07.0f_y%07.0f`.
- outputs:            `chunks` table
- parameters:
  - target_res = 250 m {stated} (l.29)
  - chunk_m = 100000 m {stated} (l.30)
  - halo_m = 3000 m {stated} (l.31)
  - dem_zoom = 9 {stated} (l.32)
  - max_tries = 3 {stated} (l.33)
  - force_rebuild = FALSE {stated} (l.35)
- choices:            100 km tiles aligned to multiples of 100 km in EPSG:3035; chunks selected against the unbuffered domain {stated}
- randomness:         none

### B3-17 Per-chunk DEM fetch, aggregation, slope, snap to 250 m grid
- section / script:   pl0_buildEUterrain.R:77-141
- inputs:             AWS Terrain Tiles through `elevatr::get_elev_raster` (network), zoom 9, AOI = chunk + 3 km halo in EPSG:3035
- operation:          Fetches the DEM for chunk + halo (`clip = "bbox"`), retrying up to 3 times; a chunk that still fails returns NA. Reprojects to EPSG:3035 if needed (terra default method). Mean-aggregates by `fact = max(1, round(250 / mean(res(dem))))` with `na.rm = TRUE`. Computes slope in degrees with `terra::terrain` (default 8-neighbour) on the aggregated DEM. Then bilinearly resamples elevation and slope onto the crop of the 250 m map_cat grid at the chunk extent (`snap = "out"`), which drops the halo. A chunk already on disk is reused without rebuilding. Failed chunks are counted, printed and dropped; the script stops only if every chunk failed.
- outputs:            `output/pl0/eu_terrain_parts/<id>.tif` (bands elevation, slope)
- parameters:
  - z = 9 {stated} (l.32, 96)
  - aggregation factor = max(1, round(250 / DEM resolution)) {inferred from l.115; actual value depends on the returned DEM resolution, see defects}
  - aggregation fun = mean, na.rm = TRUE {stated} (l.116)
  - slope unit = degrees {stated} (l.117)
  - resample method = bilinear {stated} (l.124)
- choices:            aggregate first, then compute slope (stated as mirroring the Norway DTM50 recipe); then a bilinear resample onto the shared grid; AWS Terrain Tiles as the DEM source {stated}
- randomness:         none (but network-dependent input with no version pin)

### B3-18 Merge, plausibility clamp, write
- section / script:   pl0_buildEUterrain.R:146-177
- inputs:             chunk parts
- operation:          Merges the parts into a two-band raster. Sets elevation values outside [−500, 5000] m to NA (`clamp(values = FALSE)`) after counting them, and masks slope wherever elevation is NA.
- outputs:            `output/pl0/eu_terrain_250m.tif` (elevation m, slope °; 250 m EPSG:3035). Not read by any script in this slice; the comments say `pl2_createModelingFrame.R` uses it.
- parameters:
  - elev_plausible = c(−500, 5000) m {stated} (l.156)
- choices:            implausible elevations become NA (the rows are dropped downstream, not repaired); bathymetry above −500 m is kept {stated}
- randomness:         none

### B3-19 Terrain report {diagnostic}
- section / script:   pl0_buildEUterrain.R:181-196
- inputs:             `terrain_250m`
- operation:          Prints min/median/max of elevation and slope and plots elevation.
- outputs:            console and plot device
- parameters:         —
- choices:            —
- randomness:         none

---

## pl0_collateEuropeanRaisedBog.R

### B3-20 Grid, domain and buffers
- section / script:   pl0_collateEuropeanRaisedBog.R:34-57
- inputs:             `R/config.R`; `output/pl0/epm_map_cat_250m.tif` (`grid_250m`); `EU_domain` layer
- operation:          Sources the config (for `record_settings`). Loads the 250 m grid and the domain (EPSG:3035 asserted), and buffers the domain by 5,000 m.
- outputs:            `grid_250m`, `domain`, `domain_buf`
- parameters:
  - plot_buffer_m = 250 m {stated} (l.46)
  - domain_buffer_m = 5000 m {stated} (l.47)
- choices:            the mask works on the buffered domain, presences on the unbuffered domain {stated}
- randomness:         none

### B3-21 Natura 2000 habitat filters
- section / script:   pl0_collateEuropeanRaisedBog.R:61-96
- inputs:             `data/Natura2000_end2021_rev1_gpkg/Natura2000_end2021_rev1.gpkg` layers `NaturaSite_polygon`, `HABITATS`
- operation:          Mask set `hab_mask` = HABITATS rows with HABITATCODE in {7110, 7120, 7130}, with no quality filter. Presence set `hab_pres` = HABITATCODE in {7110, 7120} AND DATAQUALITY == "G" AND (REPRESENTATIVITY is NA OR ≠ "D"). Rows with NA DATAQUALITY are dropped by `filter`. Counts are printed.
- outputs:            `hab_mask`, `hab_pres`
- parameters:
  - mask codes = 7110, 7120, 7130 {stated} (l.67)
  - presence codes = 7110, 7120 {stated} (l.75)
  - DATAQUALITY = "G" {stated} (l.76)
  - REPRESENTATIVITY ≠ "D" (NA kept) {stated} (l.77)
- choices:            the asymmetric presence and mask definitions; site attributes such as COVER_HA are not used {stated}
- randomness:         none

### B3-22 Natura site polygons
- section / script:   pl0_collateEuropeanRaisedBog.R:98-122
- inputs:             `sites` (NaturaSite_polygon; no transform applied, so it is assumed to be EPSG:3035 already), `hab_mask`, `hab_pres`
- operation:          Keeps the whole site polygons whose SITECODE appears in the habitat subset (semi-join), casts multipolygons to single POLYGON parts, makes them valid, and keeps parts that intersect `clip_to` (no clipping). Mask uses `domain_buf`; presences use the unbuffered `domain`. Presence parts get the site's pasted unique HABITATCODE and REPRESENTATIVITY, and `area_km2` per part.
- outputs:            `sites_mask`, `sites_pres` (with `area_km2`)
- parameters:
  - spatial predicate = st_intersects {stated} (l.103)
- choices:            the full site polygon (not the habitat's extent) stands for the habitat; selection is per polygon part; parts that intersect the domain are kept whole even where they extend beyond it {stated / inferred}
- randomness:         none

### B3-23 EUNIS wetland plots
- section / script:   pl0_collateEuropeanRaisedBog.R:128-133
- inputs:             `data/EUNIS/Wetland_Plot.gpkg` layer `Wetland` (→ EPSG:3035)
- operation:          `eunis_q11` = HabitatCod == "Q11"; `eunis_mask` = HabitatCod in {Q11, Q12}. No spatial restriction to the domain.
- outputs:            `eunis_q11`, `eunis_mask`
- parameters:
  - presence-location code = Q11 {stated} (l.130)
  - mask codes = Q11, Q12 {stated} (l.131)
- choices:            EUNIS used for location only {stated}
- randomness:         none

### B3-24 Presence set (rule 6)
- section / script:   pl0_collateEuropeanRaisedBog.R:137-159
- inputs:             `sites_pres`, `eunis_q11`
- operation:          Polygon parts under 1 km² are presences as they are (`source = "natura_small"`). Parts of 1 km² or more are used only through the EUNIS Q11 points that intersect any of them (`eunis_q11[large, ]`, `source = "eunis_q11_in_large_natura"`, HABITATCODE set to the literal "7110/7120"). The two sets are bound into one mixed-geometry sf of polygons and points.
- outputs:            `presences` (saved in B3-32)
- parameters:
  - large-polygon threshold = 1 km² (part area) {stated} (l.139-140)
- choices:            large polygons count only where a Q11 relevé is inside them; small polygons are not checked against Q11 {stated}
- randomness:         none

### B3-25 Presence audit {diagnostic}
- section / script:   pl0_collateEuropeanRaisedBog.R:164-202
- inputs:             `small`, `large`, `eunis_q11`; `output/predictors_global_5km_EUNorway_EPSG3035.tif` layer bio10
- operation:          Counts small, large-with-Q11 and large-without-Q11 parts and their areas. Extracts 5 km bio10 at `st_point_on_surface` of each part and summarises it as min/q25/median/q75/max (NA dropped).
- outputs:            `output/pl0/eu_presence_audit.csv`; console
- parameters:         quantiles 0, .25, .5, .75, 1 {stated} (l.179)
- choices:            —
- randomness:         none

### B3-26 Vector mask components rasterised
- section / script:   pl0_collateEuropeanRaisedBog.R:208-216
- inputs:             `sites_mask`, `eunis_mask`
- operation:          `mask_vector` = Natura 7110/7120/7130 site parts plus Q11/Q12 points buffered by 250 m. Rasterised onto `grid_250m` with `touches = TRUE` (value 1, NA elsewhere).
- outputs:            `mask_rast`; `mask_vector` (saved in B3-32)
- parameters:
  - plot buffer = 250 m {stated} (l.46, 211)
  - touches = TRUE {stated} (l.216)
- choices:            "touches" rule for the mask {stated}
- randomness:         none

### B3-27 Settings registry
- section / script:   pl0_collateEuropeanRaisedBog.R:245-253; config.R:75-102
- inputs:             literals
- operation:          `record_settings` replaces this script's rows in `output/pipeline_settings.csv` with plot_buffer_m = 250, domain_buffer_m = 5000, natura_presence_codes = 7110;7120, natura_mask_codes = 7110;7120;7130, large_polygon_km2 = 1 and epm_bog_predicate. Vectors are stored joined with ";".
- outputs:            `output/pipeline_settings.csv`
- parameters:         as listed {stated}; the codes and `large_polygon_km2` are re-typed literals rather than the variables actually used (see defects)
- choices:            —
- randomness:         none

### B3-28 EPM bog-like polygons burned to 250 m
- section / script:   pl0_collateEuropeanRaisedBog.R:228-323
- inputs:             `data/EPM2025/Tegetmeyer_etal_EPM2025_geodata_/EPM2025_vector/EPM_2025.gdb`; `output/pl0/eu_domain_area_by_country.csv` (B3-07, column ADM0_A3)
- operation:          Layer names are `<ISO3>_peat` for each domain country except FIN, plus `FIN_peat_d`, `FIN_peat_e` and `FIN_peat_u` (always added). Each layer is run through `gdal_rasterize` with `-where "peatl_type LIKE '%bog%'"`, `-burn 1 -init 0 -ot Byte -a_srs EPSG:3035`, the extent of `grid_250m` and 250 m resolution. Default pixel-centre rule (no `-at`). Parts are cached. A layer that errors is reported and skipped; the script stops only if none succeeds. The parts are summed with `na.rm = TRUE` and recoded to 0/1 (NA or 0 → 0, otherwise 1).
- outputs:            `output/pl0/epm_parts/bog_<layer>.tif`; `output/pl0/epm_boglike_250m.tif` (INT1U 0/1)
- parameters:
  - bog_where = "peatl_type LIKE '%bog%'" {stated} (l.243)
  - -burn 1, -init 0, -ot Byte, -tr 250 250 {stated} (l.278-280)
  - OGR_ORGANIZE_POLYGONS = SKIP {stated} (l.228)
  - force_rebuild_bog = FALSE {stated} (l.265)
- choices:            a substring match on "bog" defines "bog-like"; the country list comes from domain area > 50 km² (B3-07); pixel-centre rasterisation here versus `touches` for Natura/EUNIS {stated / inferred}
- randomness:         none

### B3-29 Exclusion mask M (union + one-cell dilation)
- section / script:   pl0_collateEuropeanRaisedBog.R:327-336
- inputs:             `mask_rast` (B3-26), `epm_bog` (B3-28), `grid_250m`
- operation:          M0 = (a Natura or EUNIS cell) OR (an EPM bog-like cell). Dilated by a 3×3 focal max (`na.rm = TRUE`), recoded to 1 where ≥ 1 and 0 otherwise, then masked to the non-NA cells of `grid_250m` (EPM coverage within the buffered domain).
- outputs:            `output/pl0/eu_exclusion_mask_250m.tif` (INT1U, 1 = excluded, 0 = available, NA outside coverage)
- parameters:
  - focal window = 3×3, fun = max {stated} (l.328)
- choices:            one-cell (250 m) dilation applied to the union of all components {stated}
- randomness:         none

### B3-30 Mask summary {diagnostic}
- section / script:   pl0_collateEuropeanRaisedBog.R:340-367
- inputs:             `mask_M`, `grid_250m`, presence counts
- operation:          Reports "domain cells" (the non-NA cells of `grid_250m`, which is the buffered coverage, not the domain), mask cells, the mask share and area, and presence counts. Plots M.
- outputs:            `output/pl0/eu_mask_summary.csv`
- parameters:         cell_km2 = (250/1000)² {inferred from l.340}
- choices:            —
- randomness:         none

### B3-31 Presence maps {diagnostic}
- section / script:   pl0_collateEuropeanRaisedBog.R:377-425
- inputs:             Natural Earth countries, `domain`, `presences` (point on surface)
- operation:          Draws a map of presences by source and a histogram of northing (40 bins).
- outputs:            `output/pl0/eu_presences_map.png` (8×8 in, 150 dpi), `output/pl0/eu_presences_latitude.png` (8×4 in, 150 dpi)
- parameters:         bins = 40 {stated} (l.416)
- choices:            —
- randomness:         none

### B3-32 Save presences and mask vector
- section / script:   pl0_collateEuropeanRaisedBog.R:429-435
- inputs:             `presences`, `mask_vector`
- operation:          Writes both into `data/DMraisedbog.gpkg`, overwriting the layers.
- outputs:            layers `Presences_EU` (read in B3-38) and `ExclusionMask_EU_vector` (inspection only)
- parameters:         —
- choices:            —
- randomness:         none

---

## pl0_sampleEUabsences.R

### B3-33 Seed and settings registry
- section / script:   pl0_sampleEUabsences.R:29-43; config.R:80-102
- inputs:             `R/functions.R`, `R/config.R`
- operation:          Sources the helpers, calls `set.seed(42)`, and records seed, ABSENCES_PER_BOG_PER_CLASS, LANDUSE_MAX_HUMAN_PCT and LANDUSE_MAX_NONLAND_PCT in `output/pipeline_settings.csv`.
- outputs:            RNG state; registry rows
- parameters:
  - seed = 42 {stated} (l.34)
  - ABSENCES_PER_BOG_PER_CLASS = 25 {stated} (functions.R:875)
  - LANDUSE_MAX_HUMAN_PCT = 50 % {stated} (functions.R:256)
  - LANDUSE_MAX_NONLAND_PCT = 50 % {stated} (functions.R:257)
- choices:            —
- randomness:         seed set once at l.35; no RNG calls occur between it and the draw in B3-39

### B3-34 Sampling-frame rasters
- section / script:   pl0_sampleEUabsences.R:47-64
- inputs:             `output/pl0/epm_map_cat_250m.tif`, `output/pl0/eu_exclusion_mask_250m.tif`, `EU_domain` layer, `output/predictors_global_5km_EUNorway_EPSG3035.tif` layer bio10 (5 km)
- operation:          Rasterises the unbuffered domain onto the map_cat grid with the default pixel-centre rule (`domain_mask`). Crops 5 km bio10 to the map_cat grid (`snap = "out"`) and resamples it with nearest neighbour onto the 250 m grid. Each 250 m cell therefore carries the value of its containing 5 km cell.
- outputs:            `map_cat`, `mask_M`, `domain_mask`, `bio10` (250 m)
- parameters:
  - rasterize touches = FALSE (default) {inferred from l.57, no `touches` argument}
  - bio10 resample = "near" {stated} (l.63)
  - stratification variable = "bio10" (hard-coded) {stated} (l.62)
- choices:            the stratifier takes its values from the 5 km stack, not native CHELSA or the 250 m field {stated}
- randomness:         none

### B3-35 Candidate absence pool
- section / script:   pl0_sampleEUabsences.R:69-84; functions.R:867
- inputs:             B3-34 rasters
- operation:          A cell is a candidate if it is in the domain (centre rule), has M == 0, and map_cat ∈ {0, 1}. map_cat 2, M == 1 and NA are excluded. The cells are converted to a data frame with x/y cell-centre coordinates, dropping any NA, including NA bio10. Then `response` = "nonpeat" (map_cat 0) or "otherpeat" (map_cat 1), and `stratum = findInterval(bio10, BIO10_BREAKS, rightmost.closed = TRUE)`.
- outputs:            `pool` (x, y, map_cat, bio10, response, stratum)
- parameters:
  - BIO10_BREAKS = seq(0, 25, by = 1) °C → strata 1..25, stratum s = [s−1, s) °C (25 closed on the right) {stated} (functions.R:867)
  - label map: 0 → nonpeat, 1 → otherpeat, 2 → excluded {stated} (l.70, 79)
- choices:            fixed 1 °C bins with origin 0; map_cat 2 is excluded before any count {stated}
- randomness:         none

### B3-36 Land-use and water screen on the pool
- section / script:   pl0_sampleEUabsences.R:91-102; functions.R:251-296
- inputs:             `pool` x/y; `output/pl0/landuse_screen_250m.tif` (4 bands renamed cropland, builtup, water, nodata; % cover from ESA WorldCover 10 m according to the comment)
- operation:          Extracts the screen at each pool coordinate (cell lookup). human = cropland + builtup, nonland = water + nodata. A cell is kept if both are non-NA, human ≤ 50 and nonland ≤ 50; cells without a screen value are dropped. Kept/dropped counts by class are tabulated and the pool is subset.
- outputs:            screened `pool`; `screen_pool` table (diagnostic)
- parameters:
  - max_human = 50 % {stated} (functions.R:256)
  - max_nonland = 50 % {stated} (functions.R:257)
- choices:            the screen is applied before the draw, so the targets are filled from eligible cells; NA screen counts as drop {stated}
- randomness:         none

### B3-37 Warm-flank threshold and warm strata
- section / script:   pl0_sampleEUabsences.R:110-126
- inputs:             `output/pl0/no_block_summary.csv` (from the Norway block script, not in this slice), row `quantity == "warm-flank threshold (Norway training max bio10)"`
- operation:          Reads the threshold T as a number. Warm strata = `which(BIO10_BREAKS[-1] > T)`, the strata whose upper edge exceeds T, which includes the stratum that contains T. Prints the number of pool cells with bio10 > T.
- outputs:            `warm_threshold`, `warm_strata`
- parameters:
  - T = max bio10 over the Norway training population {inferred from the row label; value not visible}
- choices:            the threshold comes from the Norway training population, not the 250 m Norway raster {stated}
- randomness:         none

### B3-38 Presence-based budget
- section / script:   pl0_sampleEUabsences.R:137-172
- inputs:             `data/DMraisedbog.gpkg` layer `Presences_EU`; `map_cat` grid; land-use screen
- operation:          Takes `st_point_on_surface` of each presence geometry (one point per polygon part or Q11 point), finds its cell in the 250 m map_cat grid, drops points outside the grid extent, and keeps one row per distinct cell. The cell need not lie in the domain or have non-NA map_cat. These cells go through the same land-use screen, and n_presence_eu is the number kept. Target per absence class = n_presence_eu × 25, for each of nonpeat and otherpeat.
- outputs:            `targets = c(nonpeat = T, otherpeat = T)`; `SCREEN_EFFECT` (diagnostic)
- parameters:
  - absences per bog per class = 25 {stated} (functions.R:875)
  - presence unit = unique 250 m cell after the screen {stated} (l.149-157)
- choices:            equal targets for both absence classes (not area-proportional), scaled to the screened EU presence cell count {stated}
- randomness:         none

### B3-39 Stratified absence draw
- section / script:   pl0_sampleEUabsences.R:176-181; functions.R:881-950
- inputs:             screened `pool`, `targets`, `warm_strata`
- operation:          For each class: `available` = cell count per stratum 1..25 (`tabulate`). Allocation (`allocate_across_strata`, floor_frac = 0.5):
  - Floor pass: each open warm stratum gets min(floor(floor(target / #open strata) × 0.5), available, remaining).
  - Water-filling: repeatedly give every stratum that still has room min(max(1, floor(remaining / #strata with room)), room, remaining), in increasing stratum order, until the budget is spent or every stratum is full.

  Then, in each stratum, `sample(idx, alloc[s])` draws cells without replacement. The drawn rows are bound and tagged `dataset = "EU"`.
- outputs:            `absences` (x, y, response, dataset, map_cat, bio10, stratum); `drawn$allocation` per class × stratum (bio10_from, bio10_to, warm, available, drawn)
- parameters:
  - floor_frac = 0.5 {stated} (functions.R:882, 916; default used, l.176)
  - n_strata = 25 {inferred from BIO10_BREAKS}
- choices:            climate-stratified draw with an equal target per stratum, capped by availability, plus a warm-stratum head start; the same function is used for the Norway block (per the comments) {stated}
- randomness:         `sample()` at functions.R:929; seeded by `set.seed(42)` (l.35)

### B3-40 Allocation and shortfall report {diagnostic}
- section / script:   pl0_sampleEUabsences.R:185-204
- inputs:             `drawn$allocation`, `absences`
- operation:          Prints the non-empty strata and writes the full allocation table. Prints class counts, the number of absences above T, and the per-class shortfall (target − drawn). A shortfall is not checked or stopped on.
- outputs:            `output/pl0/eu_absence_allocation.csv`
- parameters:         —
- choices:            —
- randomness:         none

### B3-41 Save absences
- section / script:   pl0_sampleEUabsences.R:208-211
- inputs:             `absences`
- operation:          Writes the drawn absence cell centres as CSV.
- outputs:            `output/pl0/eu_absence_coords.csv` (EPSG:3035 250 m cell centres; columns x, y, response, dataset, map_cat, bio10, stratum)
- parameters:         —
- choices:            —
- randomness:         none

### B3-42 Draw and screen plots {diagnostic}
- section / script:   pl0_sampleEUabsences.R:213-284
- inputs:             allocation, `SCREEN_EFFECT`
- operation:          Bar chart of available vs drawn cells per stratum (log10 y) by class; table of the 12 warmest stratum × class rows with fill %; bar chart of kept vs dropped by class (bog, nonpeat, otherpeat).
- outputs:            `output/pl0/eu_absence_allocation.png` (8×6 in), `output/pl0/eu_landuse_screen.png` (7×4.5 in), 150 dpi
- parameters:         —
- choices:            —
- randomness:         none

---

## Possible defects

1. **`sample()` on a single index draws the wrong cell.** functions.R:928-929. `idx <- which(sub$stratum == s); sample(idx, alloc[s])`. When a stratum holds exactly one cell (`available[s] == 1`, so `alloc[s] == 1`), `idx` has length 1 and `sample(k, 1)` draws from `1:k`. The returned row is then an arbitrary row of `sub`, usually from another stratum, possibly a duplicate of a row already drawn. Single-cell strata are most likely at the warm and cold extremes, which are the strata the design is meant to fill. Fix: `idx[sample.int(length(idx), alloc[s])]`.
2. **The warm "floor" adds to the allocation instead of setting a minimum (COMMENT≠CODE).** functions.R:887-907. The comments (l.887-888, 914 "guaranteed a floor") describe a minimum. The code first gives each warm stratum `floor(target / n_open × 0.5)` and then water-fills over all strata, warm ones included, on equal terms. When supply is ample, warm strata end with about 1.5× the per-stratum share of the other strata rather than being brought up to a floor. That changes the class's climate distribution, and the factor is not recorded in the settings registry.
3. **Water-filling remainder favours low strata.** functions.R:900-905. When `floor(remaining / length(room))` is 0, `per` = 1 and the leftover units go in increasing stratum order, so the cooler strata get them. The effect is small but systematic.
4. **The Norway-subtraction comment says "asserts"; the code only reports (COMMENT≠CODE).** pl0_buildEUdomain.R:14 says "the script asserts it is" a no-op. l.132-143 only `cat()` the removed area. No `stopifnot`.
5. **EPM bog-like layers are chosen with a different country rule than the EPM labels.** The EPM labels (map_cat) are built for every EPM country whose territory within the 5 km-buffered domain exceeds 1 km² (pl0_buildEPMmask.R:79-85). The bog-like exclusion layers are burned only for countries whose area within the unbuffered domain exceeds 50 km² (pl0_buildEUdomain.R:232 → pl0_collateEuropeanRaisedBog.R:231-238). A country with 1–50 km² of domain, or present only in the buffer, gets labelled other-peat and non-peat cells but no EPM bog-like exclusion. Mapped bogs there can become false other-peat absences, which is exactly what the comment at l.218-221 warns against. The country list is never checked against the map_cat parts.
6. **Missing EPM vector layers are skipped silently.** pl0_collateEuropeanRaisedBog.R:273-307. Any `gdal_rasterize` error (wrong layer name, I/O failure) is caught, printed and dropped; the script stops only if all layers fail. The comment expects only Austria to be missing, but nothing checks that.
7. **`FIN_peat_*` layers are always added.** pl0_collateEuropeanRaisedBog.R:236-237. They are added whether or not FIN is in `domain_iso3`. This is harmless if FIN is in the list, but it is not conditional.
8. **Comments say gdal_rasterize leaves NoData; the code uses `-init 0` (COMMENT≠CODE).** pl0_collateEuropeanRaisedBog.R:296-300 and 310-313 describe un-burned cells and all-NoData parts as NoData/NA. The command at l.278 passes `-init 0` and no `-a_nodata`, so un-burned cells are 0. The NA handling is harmless but the description is wrong.
9. **Rasterisation rule differs between mask components.** Natura/EUNIS are rasterised with `touches = TRUE` (l.216); EPM bog-like polygons use gdal_rasterize's default pixel-centre rule (l.276-282, no `-at`). Small EPM bog polygons that cover no cell centre are not burned. The one-cell dilation partly compensates. The asymmetry is not documented.
10. **Presences can lie outside the domain (COMMENT≠CODE).** The header (l.7-8) says presences are "inside the unbuffered domain". `natura_polygons()` keeps whole parts that merely intersect the domain (l.103). The Q11 points are only required to fall in such a large part (l.149), not inside the domain. The budget (pl0_sampleEUabsences.R:149-154) keeps any presence cell inside the map_cat grid extent (domain + 5 km buffer) without checking `domain_mask` or EPM coverage.
11. **Whole Natura site polygons stand for the habitat.** pl0_collateEuropeanRaisedBog.R:99-100. The semi-join is on SITECODE, so every part of a site that reports 7110/7120 anywhere becomes a presence if it is under 1 km². The sub-1 km² rule is applied to polygon parts after `st_cast("POLYGON")` (l.101, 119, 139), not to sites. This is a modelling choice, but it is easy to misread as habitat-level.
12. **Natura site CRS is assumed, not checked.** pl0_collateEuropeanRaisedBog.R:62. `sites` is never transformed or asserted to be EPSG:3035 (EUNIS is transformed, l.129). If the CRS differed, `st_filter` would error, so the run would fail loudly rather than corrupt data.
13. **Terrain zoom comment versus the actual DEM resolution (COMMENT≠CODE, external knowledge, {guessed}).** pl0_buildEUterrain.R:32 says zoom 9 is "~87 m at these latitudes". Web-Mercator zoom 9 is about 305.7 · cos(lat) m, roughly 150–200 m at 50–60°N; ~87 m is zoom 10. Then `fact = max(1, round(250 / res))` (l.115) is 1 in much of the domain (no aggregation) and 2 further north (≈300–400 m). Slope is therefore computed at a latitude-dependent scale and bilinearly resampled to 250 m (l.124). This is not the "aggregate to ~250 m by mean, then slope" recipe the comments describe (l.7-8, 112-114). The aggregation factor is neither logged nor recorded.
14. **Failed terrain chunks leave silent holes.** pl0_buildEUterrain.R:103-106, 139-142. A chunk that fails 3 times is dropped with a printed count, and the script continues. Those 100 × 100 km areas get NA terrain, and their rows are lost downstream (drop_na, per the comment l.153-154).
15. **Stale caches are reused without validation.** pl0_buildEPMmask.R:111 (`force_rebuild = FALSE`), pl0_buildEUterrain.R:79 and pl0_collateEuropeanRaisedBog.R:269 (`force_rebuild_bog = FALSE`). Cached parts are reused if the file exists, even when the domain, cutlines, `bog_where` or grid have changed. Only B3-12 re-checks content (class set), and a changed grid extent would at most fail the later merge or sum.
16. **Reprojection-corner NAs inside coverage become 0 (COMMENT≠CODE, edge case).** pl0_buildEPMmask.R:31-32 and 144-145 say cells left at 255 "stay NA". l.194 then sets every NA inside `coverage_250m` to 0. Any 255 cell that falls inside a cutline, for example where the Natural Earth outline extends beyond the source raster bbox, becomes manufactured "no peatland". Separately, `touches = TRUE` coverage (l.191) fills coastal and border cells that are only partly inside a cutline (including cells along the Norwegian border) with 0.
17. **Hard-coded stratification axis.** pl0_sampleEUabsences.R:62 hard-codes `[["bio10"]]`. config.R:45 defines `PARTITION_AXIS <- "bio10"`, and its comment (l.41-42) says this constant is also the axis of the climate-stratified absence draw. It should come from the config. `BIO10_BREAKS`, `ABSENCES_PER_BOG_PER_CLASS` and the `LANDUSE_*` constants are also shared constants kept in functions.R, against config.R's stated policy (l.5-9).
18. **Settings registry entries are re-typed literals.** pl0_collateEuropeanRaisedBog.R:249-251 records `natura_presence_codes`, `natura_mask_codes` and `large_polygon_km2 = 1` as new literals instead of the values used at l.67, 75 and 139-140, so the registry can drift from behaviour. The registry also omits elev_plausible, dem_zoom, the 50 km² and 1 km² country cut-offs (other scripts do not register at all), floor_frac, BIO10_BREAKS and warm_threshold.
19. **Missing warm-threshold row is not caught.** pl0_sampleEUabsences.R:110-118. If `no_block_summary.csv` lacks the row, `warm_threshold` is `numeric(0)`, `warm_strata` becomes `integer(0)`, and the draw runs with no warm floor. Only the printed messages would show it. Nothing checks length 1 or that the value is finite. The input's freshness is also not checked (`assert_fresher` exists but is unused).
20. **Out-of-range bio10 is lost silently.** pl0_sampleEUabsences.R:80 with functions.R:921. `findInterval` gives stratum 0 for bio10 < 0 and 26 for bio10 > 25, and `tabulate(nbins = 25)` ignores both, so such cells can never be drawn and nothing reports it. The comments give an EU range of 6.1–21, so this is probably inert.
21. **No check on target shortfall.** pl0_sampleEUabsences.R:199-204 prints target − drawn but neither warns nor stops.
22. **Domain-cell count in the mask summary is mislabelled.** pl0_collateEuropeanRaisedBog.R:342 and 346. "domain cells at 250 m" counts the non-NA cells of the EPM grid, which is coverage within the 5 km-buffered domain, so the "mask share of domain" denominator is not the domain. Diagnostic only.
23. **`rename(kept = TRUE, dropped = FALSE)` fails if a value is absent.** pl0_sampleEUabsences.R:97-98 (and the same pattern via SCREEN_EFFECT). If the screen drops nothing, or keeps nothing, the column does not exist and `rename` errors.
24. **Outputs never used inside this slice.** `EPM_coverage` gpkg layer (pl0_buildEUdomain.R:267-273), `output/pl0/epm_coverage_250m.tif` (pl0_buildEPMmask.R:202-206), `output/pl0/eu_domain_summary.csv` (pl0_buildEUdomain.R:221), `ExclusionMask_EU_vector` (pl0_collateEuropeanRaisedBog.R:431). `eu_terrain_250m.tif` is not read here either, but comments say pl2 uses it.
25. **Plots go to the default device.** pl0_buildEUdomain.R:243-256 and the `plot()` calls at pl0_buildEPMmask.R:229 and pl0_buildEUterrain.R:194: the ggplot is neither assigned nor `ggsave`d, and the plots are not saved explicitly. Under Rscript they go to `Rplots.pdf`. Diagnostic only.
26. **Terrain input is not reproducible.** pl0_buildEUterrain.R:96. AWS Terrain Tiles are fetched live with no version or date pin, so a re-run may differ.
27. **The bio10 stratifier comes from the 5 km stack.** pl0_sampleEUabsences.R:62-63. Cells are assigned by nearest-neighbour resampling of the 5 km bio10, while the modelling frame (functions.R:158-178) samples native CHELSA bilinearly at 250 m cell centres. A drawn absence's `stratum` and `bio10` columns can therefore disagree with its training-frame bio10, especially near bin edges.
28. **Hard-coded counts in comments.** pl0_buildEPMmask.R:12-13 ("Only the ten countries") and pl0_sampleEUabsences.R:134 ("701 geometries become 524 cells") state numbers the code neither computes nor checks.

## Files read and written

**Read (inputs)**
- `output/predictors_global_5km_EUNorway_EPSG3035.tif` (pl0_buildEUdomain.R:34; pl0_collateEuropeanRaisedBog.R:165; pl0_sampleEUabsences.R:62)
- `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (pl0_buildEUdomain.R:177)
- `output/predictors_regional_250m_Norway_future_EPSG3035.tif` (pl0_buildEUdomain.R:181)
- `data/Tanneberger/mire_region_general/mire_region_general.shp` (pl0_buildEUdomain.R:52)
- `data/ne_50m_admin_0_countries/ne_50m_admin_0_countries.shp` (pl0_buildEUdomain.R:69; pl0_buildEPMmask.R:61; pl0_collateEuropeanRaisedBog.R:378)
- `data/EPM2025/Tegetmeyer_etal_EPM2025_geodata_/EPM2025_raster/*tif.zip` (listing: pl0_buildEUdomain.R:100, pl0_buildEPMmask.R:67; contents via /vsizip: pl0_buildEPMmask.R:116-119, 128)
- `data/EPM2025/Tegetmeyer_etal_EPM2025_geodata_/EPM2025_vector/EPM_2025.gdb`, layers `<ISO3>_peat` and `FIN_peat_{d,e,u}` (pl0_collateEuropeanRaisedBog.R:229, 276)
- `data/DMraisedbog.gpkg` layer `EU_domain` (pl0_buildEPMmask.R:56; pl0_buildEUterrain.R:41; pl0_collateEuropeanRaisedBog.R:55; pl0_sampleEUabsences.R:53)
- `data/DMraisedbog.gpkg` layer `Presences_EU` (pl0_sampleEUabsences.R:137-140)
- `output/pl0/epm_parts/cutlines.gpkg` layer `cut` (by gdalwarp, pl0_buildEPMmask.R:135)
- `output/pl0/epm_parts/<ISO3>_map_cat_250m.tif` (cached and re-read, pl0_buildEPMmask.R:111, 146, 167, 178)
- `output/pl0/epm_map_cat_250m.tif` (pl0_buildEUterrain.R:39; pl0_collateEuropeanRaisedBog.R:53; pl0_sampleEUabsences.R:47)
- AWS Terrain Tiles via `elevatr::get_elev_raster` (network; pl0_buildEUterrain.R:96)
- `output/pl0/eu_terrain_parts/<id>.tif` (cached and re-read, pl0_buildEUterrain.R:79, 146)
- `data/Natura2000_end2021_rev1_gpkg/Natura2000_end2021_rev1.gpkg` layers `NaturaSite_polygon`, `HABITATS` (pl0_collateEuropeanRaisedBog.R:61-63)
- `data/EUNIS/Wetland_Plot.gpkg` layer `Wetland` (pl0_collateEuropeanRaisedBog.R:128)
- `output/pl0/eu_domain_area_by_country.csv` (pl0_collateEuropeanRaisedBog.R:231-234)
- `output/pl0/epm_parts/bog_<layer>.tif` (pl0_collateEuropeanRaisedBog.R:299, 314)
- `output/pl0/epm_boglike_250m.tif` (re-read, pl0_collateEuropeanRaisedBog.R:322)
- `output/pl0/eu_exclusion_mask_250m.tif` (pl0_sampleEUabsences.R:48)
- `output/pl0/landuse_screen_250m.tif` (functions.R:251, 274 via pl0_sampleEUabsences.R:91, 156)
- `output/pl0/no_block_summary.csv` (pl0_sampleEUabsences.R:110-113)
- `output/pipeline_settings.csv` (read before rewrite by record_settings, config.R:94-95)
- `R/config.R` (pl0_collateEuropeanRaisedBog.R:34; pl0_sampleEUabsences.R:30), `R/functions.R` (pl0_sampleEUabsences.R:29)

**Written (outputs)**
- `output/pl0/eu_domain_summary.csv` (pl0_buildEUdomain.R:221)
- `output/pl0/eu_domain_area_by_country.csv` (pl0_buildEUdomain.R:235-239)
- `data/DMraisedbog.gpkg` layers `EU_domain`, `EPM_coverage` (pl0_buildEUdomain.R:260-273)
- `output/pl0/epm_parts/cutlines.gpkg` (pl0_buildEPMmask.R:88)
- `output/pl0/epm_parts/<ISO3>_map_cat_250m.tif` (pl0_buildEPMmask.R:149-153); temp warp file (tempfile, deleted, l.125-126)
- `output/pl0/epm_map_cat_250m.tif` (pl0_buildEPMmask.R:197-201)
- `output/pl0/epm_coverage_250m.tif` (pl0_buildEPMmask.R:202-206)
- `output/pl0/epm_map_cat_summary.csv` (pl0_buildEPMmask.R:227)
- `output/pl0/eu_terrain_parts/<id>.tif` (pl0_buildEUterrain.R:126-129)
- `output/pl0/eu_terrain_250m.tif` (pl0_buildEUterrain.R:174-177)
- `output/pl0/eu_presence_audit.csv` (pl0_collateEuropeanRaisedBog.R:198)
- `output/pipeline_settings.csv` (config.R:100 via pl0_collateEuropeanRaisedBog.R:245 and pl0_sampleEUabsences.R:37)
- `output/pl0/epm_parts/bog_<layer>.tif` (pl0_collateEuropeanRaisedBog.R:276)
- `output/pl0/epm_boglike_250m.tif` (pl0_collateEuropeanRaisedBog.R:318-321)
- `output/pl0/eu_exclusion_mask_250m.tif` (pl0_collateEuropeanRaisedBog.R:333-336)
- `output/pl0/eu_mask_summary.csv` (pl0_collateEuropeanRaisedBog.R:365)
- `output/pl0/eu_presences_map.png`, `output/pl0/eu_presences_latitude.png` (pl0_collateEuropeanRaisedBog.R:409, 425)
- `data/DMraisedbog.gpkg` layers `Presences_EU`, `ExclusionMask_EU_vector` (pl0_collateEuropeanRaisedBog.R:429-432)
- `output/pl0/eu_absence_allocation.csv` (pl0_sampleEUabsences.R:186-190)
- `output/pl0/eu_absence_coords.csv` (pl0_sampleEUabsences.R:208-209)
- `output/pl0/eu_absence_allocation.png`, `output/pl0/eu_landuse_screen.png` (pl0_sampleEUabsences.R:250, 284)
- default graphics device (e.g. `Rplots.pdf`) from unsaved plots (pl0_buildEUdomain.R:243; pl0_buildEPMmask.R:229; pl0_buildEUterrain.R:194; pl0_collateEuropeanRaisedBog.R:367)

Files opened: config.R, functions.R, pl0_buildEUdomain.R, pl0_buildEPMmask.R, pl0_buildEUterrain.R, pl0_collateEuropeanRaisedBog.R, pl0_sampleEUabsences.R
