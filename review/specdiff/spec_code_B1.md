# Code spec B1 — Lyngstad collation, survey footprint, presence/absence rasterisation, land-use screen, Norway block labelling

Scripts (in run order): `pl0_collateLyngstad.R`, `pl0_collateLyngstadExtent.R`, `pl0_rasterizePresenceAbsence.R`, `pl0_buildLandUseScreen.R`, `pl0_labelNorwayBlock.R`; helpers `config.R`, `functions.R`.
Paths in the code are relative to the project root (e.g. `R/config.R`, `R/functions.R`); the copies here are `config.R` / `functions.R`.

---

## pl0_collateLyngstad.R

### B1-01 Read raw Lyngstad survey shapefiles
- section / script:   pl0_collateLyngstad.R:11-13
- inputs:             every file in `data/Lyngstad/rawdata20240212` whose name matches the regex `.shp` (unanchored, so any name with any character followed by "shp"); CRS as stored in the files
- operation:          Lists the files (alphabetical order from `list.files`) and reads each with `sf::st_read` into a list of sf objects.
- outputs:            list `polygons` (one sf per file)
- parameters:         `pattern = '.shp'` {stated} (pl0_collateLyngstad.R:11)
- choices:            file discovery by regex rather than explicit list {stated}
- randomness:         none

### B1-02 Print stored CRS {diagnostic}
- section / script:   pl0_collateLyngstad.R:15-16
- inputs:             `polygons` list
- operation:          Prints `st_crs` of every file; result not stored.
- outputs:            console only
- parameters:         none
- choices:            none
- randomness:         none

### B1-03 Override CRS per file, reproject to EPSG:25833, merge
- section / script:   pl0_collateLyngstad.R:17-31
- inputs:             `polygons` list (B1-01)
- operation:          A hand-typed table assigns EPSG:25832 to files 1–7 and 9 and EPSG:25833 to file 8 (`8_Nordland_200312f.shp`); `st_set_crs` is applied **positionally** (`map2` over list order and the table's `crs` column; the `file` column is never used for matching), overwriting whatever CRS was stored. All are then transformed to EPSG:25833 and row-bound with a new column `fileindex` = list position ("1"…"9").
- outputs:            sf `polygons`, EPSG:25833, all attributes of all files + `fileindex`
- parameters:         
  - `crs file 1-7, 9 = 25832` {stated} (pl0_collateLyngstad.R:18-24, 26)
  - `crs file 8 = 25833` {stated} (pl0_collateLyngstad.R:25)
  - `target crs = EPSG:25833` {stated} (pl0_collateLyngstad.R:30)
- choices:            CRS declared manually instead of trusted from .prj {stated}; common CRS UTM 33N {stated}
- randomness:         none

### B1-04 Norway outline and polygon-centroid map {diagnostic}
- section / script:   pl0_collateLyngstad.R:33-41
- inputs:             Natural Earth country polygon "Norway", scale 10 (rnaturalearth); `polygons`
- operation:          Crops Norway to lon 4–32, lat 57–72, transforms to EPSG:25833, plots its border and the centroids of all survey polygons.
- outputs:            plot only (`norway` is reused only for further plots, B1-10)
- parameters:         
  - `scale = 10` {stated} (:33)
  - `xmin = 4, xmax = 32, ymin = 57, ymax = 72` [degrees] {stated} (:35)
- choices:            none affecting data
- randomness:         none

### B1-05 DBF vs. shapefile attribute comparison {diagnostic}
- section / script:   pl0_collateLyngstad.R:44-50
- inputs:             files in `data/Lyngstad/rawdata20240212` matching regex `.dbf` (unanchored)
- operation:          Reads each DBF with `foreign::read.dbf`, binds them, prints column names of both and whether all DBF columns are in `polygons`.
- outputs:            console only; `dbfs` not used later
- parameters:         `pattern = '.dbf'` {stated} (:44)
- choices:            none
- randomness:         none

### B1-06 Geometry validity check and repair
- section / script:   pl0_collateLyngstad.R:57-59
- inputs:             `polygons` (EPSG:25833)
- operation:          Prints whether all geometries are POLYGON and whether all are valid (diagnostic), then applies `st_make_valid` to every feature unconditionally.
- outputs:            `validpolygons` (EPSG:25833)
- parameters:         none
- choices:            repair with `st_make_valid` (GEOS default method) {stated}
- randomness:         none

### B1-07 Overlap check {diagnostic}
- section / script:   pl0_collateLyngstad.R:60-61
- inputs:             `validpolygons`
- operation:          Self-intersection with `st_intersection(validpolygons)` and plot of `n.overlaps`. Result `overlap` never used.
- outputs:            plot only
- parameters:         none
- choices:            none
- randomness:         none

### B1-08 Duplicate-ID counts {diagnostic}
- section / script:   pl0_collateLyngstad.R:64-68
- inputs:             `validpolygons`
- operation:          Prints row count vs. number of distinct (`fileindex`,`POLY_ID`,`MYRID`) and (`fileindex`,`POLY_ID`). No rows are removed.
- outputs:            console only
- parameters:         none
- choices:            duplicates are not removed {stated}
- randomness:         none

### B1-09 Select raised-bog polygons by mire type
- section / script:   pl0_collateLyngstad.R:71-72
- inputs:             `validpolygons`, attribute `M_TYPE`
- operation:          Keeps features where `grepl("A", M_TYPE)` is TRUE, i.e. `M_TYPE` contains an upper-case "A" **anywhere in the string** (not only equal to / starting with "A"). Features with NA `M_TYPE` are dropped.
- outputs:            `rb` (EPSG:25833)
- parameters:         `M_TYPE pattern = "A"` (substring, case-sensitive) {stated} (:72)
- choices:            raised bog defined as any M_TYPE code containing "A" {stated}
- randomness:         none

### B1-10 Raised-bog map and counts {diagnostic}
- section / script:   pl0_collateLyngstad.R:74-86
- inputs:             `norway`, `rb`
- operation:          Plots centroids of bogs dissolved by `MYRID`; prints `nrow(rb)` and number of distinct (`POLY_ID`,`MYRID`).
- outputs:            plot/console only
- parameters:         none
- choices:            none
- randomness:         none

### B1-11 Dissolve bog polygons into contiguous polygons
- section / script:   pl0_collateLyngstad.R:88-93
- inputs:             `rb`
- operation:          Unions all raised-bog geometries into one geometry (`st_union`), then splits it into single-part polygons (`st_cast("POLYGON")`). Touching/overlapping polygons (including ones from different files or different `MYRID`s) merge into one; all attributes are discarded.
- outputs:            `rb`: sf of attribute-less contiguous POLYGONs, EPSG:25833
- parameters:         none
- choices:            presence unit = contiguous dissolved polygon, attributes dropped {stated}
- randomness:         none

### B1-12 Bog area histogram and median side length {diagnostic}
- section / script:   pl0_collateLyngstad.R:95-104
- inputs:             `rb`
- operation:          Histogram of polygon areas in ha; prints sqrt(median area in m²) as a "median side length" assuming square bogs.
- outputs:            plot/console only
- parameters:         area unit ha → m² {stated} (:97, :101-103)
- choices:            none
- randomness:         none

### B1-13 Write all survey polygons
- section / script:   pl0_collateLyngstad.R:108-112
- inputs:             `validpolygons` (all mire types, not only "A")
- operation:          Drops columns `AREA`, `PERIMETER`, `X`, `Y`, `KOORDH` and writes the rest (overwriting the layer).
- outputs:            `data/DMraisedbog.gpkg`, layer `lyngstad-polygons`, EPSG:25833 (not read by any later script in this slice)
- parameters:         dropped columns `AREA, PERIMETER, X, Y, KOORDH` {stated} (:109)
- choices:            none
- randomness:         none

### B1-14 Write dissolved raised-bog polygons
- section / script:   pl0_collateLyngstad.R:113-116
- inputs:             `rb` (B1-11)
- operation:          Writes the dissolved polygons, overwriting the layer.
- outputs:            `data/DMraisedbog.gpkg`, layer `lyngstad-MTYPE_A`, EPSG:25833 → used in B1-25
- parameters:         none
- choices:            none
- randomness:         none

---

## pl0_collateLyngstadExtent.R

### B1-15 Read image reference tables from the Lyngstad reports
- section / script:   pl0_collateLyngstadExtent.R:10-16
- inputs:             `data/NiB/lyngstad-tabell3.csv` (imagery listed in reports), `data/NiB/lyngstad-tabell3mangler.csv` (imagery not in reports but in the dataset)
- operation:          Reads both with column types `ccdcc` (char, char, double, char, char) and row-binds them. Columns used later: `nib_project_id`, `stripe`, `number`.
- outputs:            `lyngstad`
- parameters:         `col_types = 'ccdcc'` {stated} (:10, :14)
- choices:            inclusion of the "mangler" (missing-from-reports) imagery {stated}
- randomness:         none

### B1-16 Read NiB (Norge i bilder) image footprint polygons
- section / script:   pl0_collateLyngstadExtent.R:18-26
- inputs:             all files under `data/NiB/` (recursive) matching regex `.gpkg`; CRS as stored (not stated in code)
- operation:          Reads each with `st_read` (default/first layer) and row-binds. Fields used: `nib_project_id`, `prosjektnavn`, `pixelstorrelse`, `stripenummer`, `bildenummer`, geometry column `shape`.
- outputs:            `polygons` (one row per image footprint)
- parameters:         `pattern = '.gpkg'`, `recursive = TRUE` {stated} (:20-22)
- choices:            none
- randomness:         none

### B1-17 Normalise stripe numbers
- section / script:   pl0_collateLyngstadExtent.R:32-53
- inputs:             `polygons$stripenummer`; `lyngstad$stripe`, `lyngstad$number`
- operation:          Where a stripe value is all digits (`^\d+$`), it is converted to numeric and back to character (stripping leading zeros); other values kept unchanged → `stripenummer_clean` / `stripe_clean`. In the reference table, `is_range` = `number` contains "-". Image numbers (`bildenummer`, `number`) are **not** normalised.
- outputs:            `polygons_clean`, `lyngstad_clean`
- parameters:         numeric pattern `^\\d+$` {stated} (:36, :48); range marker `"-"` {stated} (:52)
- choices:            leading-zero normalisation for stripes only {stated}
- randomness:         none

### B1-18 Expand image-number ranges
- section / script:   pl0_collateLyngstadExtent.R:56-86
- inputs:             `lyngstad_clean`
- operation:          Splits rows into: `number == "alle"` (flag `is_alle = TRUE`, placeholder `bildenummer = "match_all"`); non-range non-"alle" rows (`bildenummer = number` as written); range rows, expanded to one row per integer from the leading digit run to the trailing digit run (`seq(start_num, end_num)`), `bildenummer` = integer as character (no leading zeros). Rows with NA `number` fall into none of the three filters and are dropped.
- outputs:            `lyngstad_expanded`
- parameters:         `"alle"` keyword {stated} (:59, :64, :69); range bounds regex `^\\d+` / `\\d+$` {stated} (:71-72)
- choices:            ranges treated as inclusive integer sequences {stated}
- randomness:         none

### B1-19 Split reference into match levels
- section / script:   pl0_collateLyngstadExtent.R:90-102
- inputs:             `lyngstad_expanded`
- operation:          `lyngstad_specific`: `is_alle == FALSE` → keys (`nib_project_id`,`stripe_clean`,`bildenummer`). `lyngstad_alle`: number "alle" and `stripe_clean != "alle"` → keys (`nib_project_id`,`stripe_clean`). `lyngstad_alle_alle`: number "alle" and stripe "alle" → key `nib_project_id`.
- outputs:            three key tables
- parameters:         none beyond "alle" {stated}
- choices:            three-level matching (image / whole stripe / whole project) {stated}
- randomness:         none

### B1-20 Select surveyed image footprints
- section / script:   pl0_collateLyngstadExtent.R:105-151
- inputs:             `polygons_clean`, three key tables (B1-19)
- operation:          Semi-joins footprints on (project, clean stripe, `bildenummer` as raw string), on (project, clean stripe), and on project only; row-binds the three results, removes duplicates on (`nib_project_id`, raw `stripenummer`, `bildenummer`) keeping the first row, and keeps columns `nib_project_id, prosjektnavn, pixelstorrelse, stripenummer, stripenummer_clean, bildenummer, shape`.
- outputs:            `polygons_filtered`
- parameters:         join keys as above {stated} (:108-112, :119-122, :129-131); dedup keys {stated} (:141)
- choices:            exact string match on image number (no normalisation) {stated}
- randomness:         none

### B1-21 Image counts per project {diagnostic}
- section / script:   pl0_collateLyngstadExtent.R:157-160
- inputs:             `polygons_filtered`
- operation:          Prints number of footprints per (`prosjektnavn`, `nib_project_id`).
- outputs:            console only
- parameters:         none
- choices:            none
- randomness:         none

### B1-22 Add Lyngstad 2016 searched-orthophoto area
- section / script:   pl0_collateLyngstadExtent.R:164-175
- inputs:             `data/Lyngstad/Lyngstad2016-Fig1.gpkg`, layer `searched-orthophoto`
- operation:          Transforms to the CRS of `polygons_filtered`, renames its geometry column to match, and row-binds it to `polygons_filtered` (its attribute columns, if any differ, are filled with NA in the other rows; `nib_project_id`/`prosjektnavn` are NA for these rows unless present in the layer). `tail()` print is diagnostic.
- outputs:            `polygons_filtered` (augmented)
- parameters:         layer name `searched-orthophoto` {stated} (:166)
- choices:            orthophoto area digitised from a report figure is added to the footprint {stated}
- randomness:         none

### B1-23 Dissolve footprint per project and in total
- section / script:   pl0_collateLyngstadExtent.R:179-191
- inputs:             `polygons_filtered`
- operation:          Groups by (`nib_project_id`, `prosjektnavn`) and unions geometries per group (`summarize()`), giving one (multi)polygon per project (rows from B1-22 with NA keys form their own group). Then unions all project geometries into a single geometry `footprint_total` (an `sfc`, no attributes). Both are plotted (plots diagnostic).
- outputs:            `footprint_projects`, `footprint_total` (CRS of the NiB gpkgs)
- parameters:         none
- choices:            survey area = union of all matched image footprints + 2016 orthophoto area {stated}
- randomness:         none

### B1-24 Write footprint layers
- section / script:   pl0_collateLyngstadExtent.R:194-213
- inputs:             `polygons_filtered`, `footprint_projects`, `footprint_total`
- operation:          Writes three layers, overwriting.
- outputs:            `data/DMraisedbog.gpkg` layers `nib-lyngstad-polygons`, `nib-lyngstad-projects`, `nib-lyngstad-footprint` (only the last is read later, B1-25)
- parameters:         layer names {stated} (:197, :204, :211)
- choices:            none
- randomness:         none

---

## pl0_rasterizePresenceAbsence.R

### B1-25 Load modelling grid and vector inputs
- section / script:   pl0_rasterizePresenceAbsence.R:10-17
- inputs:             `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (multi-layer predictor stack, EPSG:3035, 250 m per file name); `data/DMraisedbog.gpkg` layers `lyngstad-MTYPE_A` (B1-14) and `nib-lyngstad-footprint` (B1-24)
- operation:          Reads the raster as the template grid; reprojects both vector layers to the raster CRS.
- outputs:            `regional_raster`, `lyngstad`, `nib_footprint` (EPSG:3035)
- parameters:         `crs_common = crs(regional_raster)` = EPSG:3035 {inferred from file name}; resolution 250 m {inferred from file name}
- choices:            grid = existing Norway predictor stack {stated}
- randomness:         none

### B1-26 Rasterise presences
- section / script:   pl0_rasterizePresenceAbsence.R:20-27
- inputs:             `lyngstad` polygons, template `regional_raster`
- operation:          `terra::rasterize` with value 1 for cells whose **centre** falls inside a bog polygon (`touches = FALSE`), 0 elsewhere (`background = 0`, over the whole raster extent, not masked by predictor NA). Cells with value 1 are converted to cell-centre coordinates.
- outputs:            `presence_raster`; `table1` (columns `x`,`y`, EPSG:3035 cell centres)
- parameters:         
  - `touches = FALSE` {stated} (:24)
  - `background = 0` {stated} (:23)
  - presence value `== 1` {stated} (:25)
- choices:            cell-centre rule (no area-fraction threshold) {stated}
- randomness:         none

### B1-27 Rasterise footprint and derive absences
- section / script:   pl0_rasterizePresenceAbsence.R:30-38
- inputs:             `nib_footprint`, `presence_raster`, template
- operation:          Rasterises the footprint the same way (centre rule, background 0), computes `footprint − presence`; cells with value 1 (centre inside footprint and not a presence cell) are absences. Cells partly covered by a bog but whose centre is not are absences. Presence cells outside the footprint (value −1) are not affected; presences are **not** restricted to the footprint.
- outputs:            `table2` (columns `x`,`y`, EPSG:3035 cell centres)
- parameters:         `touches = FALSE`, `background = 0` {stated} (:33-34); absence value `== 1` {stated} (:36)
- choices:            absence population = all footprint cells minus presence cells, no buffer around bogs {stated}
- randomness:         none

### B1-28 Write presence/absence coordinate tables
- section / script:   pl0_rasterizePresenceAbsence.R:41-42
- inputs:             `table1`, `table2`
- operation:          Writes CSVs.
- outputs:            `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv` → B1-40
- parameters:         none
- choices:            none
- randomness:         none

### B1-29 Counts {diagnostic}
- section / script:   pl0_rasterizePresenceAbsence.R:45-46
- inputs:             `table1`, `table2`
- operation:          Prints row counts.
- outputs:            console only
- parameters:         none
- choices:            none
- randomness:         none

---

## pl0_buildLandUseScreen.R

### B1-30 Settings and registry
- section / script:   pl0_buildLandUseScreen.R:49-73; config.R:75-102
- inputs:             `R/config.R`; existing `output/pipeline_settings.csv` if present
- operation:          Creates output dirs; sets constants; `record_settings` replaces this script's rows in `output/pipeline_settings.csv` with `target_res_m`, `worldcover_version`, `worldcover_year` (values `format()`-ed, vectors `;`-joined).
- outputs:            `output/pipeline_settings.csv` (bookkeeping)
- parameters:         
  - `crs_3035 = "EPSG:3035"` {stated} (:54)
  - `target_res = 250` [m] {stated} (:55)
  - `force_rebuild = FALSE` {stated} (:58)
  - `wc_version = "v200"` {stated} (:60)
  - `wc_year = "2021"` {stated} (:61)
- choices:            ESA WorldCover v200 (2021) as land-cover source {stated}
- randomness:         none

### B1-31 Build processing domain (EU block + Norway grid bbox)
- section / script:   pl0_buildLandUseScreen.R:88-96
- inputs:             `data/DMraisedbog.gpkg` layer `EU_domain` (asserted EPSG:3035); `output/ar50_250m_land_EPSG3035.tif`
- operation:          Norway domain = rectangular bounding box of the AR50 250 m grid (not the Norway outline or the predictor grid). Domain = union(EU domain geometries) ∪ Norway bbox, then `st_make_valid`.
- outputs:            `domain` (EPSG:3035)
- parameters:         EPSG check `== 3035` {stated} (:89)
- choices:            screen built over both blocks with one rule {stated}
- randomness:         none

### B1-32 Enumerate WorldCover 3°×3° tiles
- section / script:   pl0_buildLandUseScreen.R:103-133
- inputs:             `domain`
- operation:          With s2 off (planar lon/lat), transforms the domain to EPSG:4326, takes its bbox, builds all tile SW corners from floor(min/3)·3 to floor(max/3)·3 in 3° steps, names them `N|S{lat:02d}E|W{lon:03d}`, and keeps tiles whose 3°×3° box intersects the domain.
- outputs:            `tiles` (lon, lat, tile name)
- parameters:         tile size `3` [deg] {stated} (:108-109, :124-125); `sf_use_s2(FALSE)` {stated} (:103)
- choices:            planar intersection test in lon/lat {stated}
- randomness:         none

### B1-33 Keep only locally present tiles
- section / script:   pl0_buildLandUseScreen.R:135-159
- inputs:             `data/ESA_WorldCover/ESA_WorldCover_10m_2021_v200_<tile>_Map.tif`
- operation:          Checks local file existence; prints counts and missing tile names with the S3 base URL; drops missing tiles and continues. No download and no HTTP request is made.
- outputs:            `tiles` (available only)
- parameters:         base URL `https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map` {stated} (:69-72) — printed only
- choices:            missing tiles silently skipped (only printed) {stated}
- randomness:         none

### B1-34 Per-tile VRT of class indicators
- section / script:   pl0_buildLandUseScreen.R:80-84, 173-228
- inputs:             one WorldCover 10 m tile (EPSG:4326, categorical classes 10–100, NoData 0)
- operation:          Writes a 4-band Float32 VRT over the tile (SRS hard-coded EPSG:4326, geotransform from the tile extent), each band a `ComplexSource` with a LUT making a 0/1 indicator: cropland (class 40), built-up (50), water (80) via LUT `0:0,c−1:0,c:1,c+1:0,100:0`; band 4 "nodata" via LUT `0:1,1:0,100:0` (source value 0 → 1). Grassland (30) and all other classes are not represented.
- outputs:            temporary VRT; band names `cropland, builtup, water, nodata`
- parameters:         
  - `cropland = 40` {stated} (:81)
  - `builtup = 50` {stated} (:82)
  - `water = 80` {stated} (:83)
  - nodata LUT `"0:1,1:0,100:0"` {stated} (:188)
- choices:            human = cropland + built-up only (grassland excluded); WorldCover no-data treated as open ocean {stated}
- randomness:         none

### B1-35 Warp tiles to 250 m fractional cover (percent)
- section / script:   pl0_buildLandUseScreen.R:230-281
- inputs:             per-tile VRT (B1-34); cached parts `output/pl0/landuse_parts/<tile>_250m.tif`
- operation:          If a cached part exists and `force_rebuild` is FALSE it is reused unchanged. Otherwise `gdalwarp` to EPSG:3035, 250 m, target-aligned (`-tap`, i.e. cell edges at multiples of 250 m), `-r average` (mean of 10 m indicators = class fraction), full resolution (`-ovr NONE`), no source nodata (`-srcnodata None`), Float32; then `round(r*100)` and saved as INT1U integer percent.
- outputs:            one 4-band INT1U GeoTIFF per tile in `output/pl0/landuse_parts/`
- parameters:         
  - `-t_srs EPSG:3035` {stated} (:248)
  - `-tr 250 250`, `-tap` {stated} (:249)
  - `-r average` {stated} (:250)
  - `-ovr NONE` {stated} (:252)
  - `-srcnodata None` {stated} (:255)
  - scale `×100`, `round`, `INT1U` {stated} (:267, :270)
- choices:            fractional cover by area-averaging at full source resolution; integer-percent storage {stated}
- randomness:         none

### B1-36 Merge tiles into the screen raster
- section / script:   pl0_buildLandUseScreen.R:285-295
- inputs:             tile parts
- operation:          `terra::merge` of all parts (in overlapping cells, the value of the earlier part in `tiles` order wins); bands named `cropland, builtup, water, nodata`; written as INT1U. Cells not covered by any available tile are NA.
- outputs:            `output/pl0/landuse_screen_250m.tif` (EPSG:3035, 250 m, 4 bands, integer %) → B1-43, B1-44
- parameters:         `datatype = "INT1U"`, LZW, tiled {stated} (:290-292)
- choices:            none
- randomness:         none

### B1-37 Domain-wide mean human / nonland percent {diagnostic}
- section / script:   pl0_buildLandUseScreen.R:302-310
- inputs:             screen raster
- operation:          Prints global means of cropland+builtup and water+nodata (NA removed).
- outputs:            console only
- parameters:         none
- choices:            none
- randomness:         none

### B1-38 Tile index CSV
- section / script:   pl0_buildLandUseScreen.R:312-316
- inputs:             `tiles`, `parts`
- operation:          Writes tile name → part path.
- outputs:            `output/pl0/landuse_parts_index.csv` (not read later in this slice)
- parameters:         none
- choices:            none
- randomness:         none

---

## pl0_labelNorwayBlock.R

### B1-39 Settings and seed
- section / script:   pl0_labelNorwayBlock.R:45-66; functions.R:867, 875, 256-257
- inputs:             `R/functions.R`, `R/config.R`
- operation:          Sets RNG seed; defines artype_60 band edges; records settings (seed, band edges, `ABSENCES_PER_BOG_PER_CLASS`, stratum width = unique(diff(BIO10_BREAKS)) = 1, screen thresholds) in `output/pipeline_settings.csv`.
- outputs:            constants; registry rows
- parameters:         
  - `seed = 42` {stated} (:50-51)
  - `otherpeat_min = 0.5` [artype_60 fraction] {stated} (:54)
  - `nonpeat_max = 0.1` [artype_60 fraction] {stated} (:55)
  - `ABSENCES_PER_BOG_PER_CLASS = 25` {stated} (functions.R:875)
  - `BIO10_BREAKS = seq(0, 25, by = 1)` [°C] {stated} (functions.R:867) → 25 strata of width 1 °C {inferred}
  - `LANDUSE_MAX_HUMAN_PCT = 50` [%] {stated} (functions.R:256)
  - `LANDUSE_MAX_NONLAND_PCT = 50` [%] {stated} (functions.R:257)
- choices:            fixed 1 °C bio10 bins with origin 0 {stated}
- randomness:         `set.seed(42)` (:51) governs the draw in B1-47

### B1-40 Read inputs and extract artype_60 / bio10 at absence cells
- section / script:   pl0_labelNorwayBlock.R:70-87
- inputs:             `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (layers `artype_60`, `bio10`); `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv` (B1-28)
- operation:          `terra::extract` (simple, cell value) of `artype_60` and `bio10` at every absence-candidate coordinate.
- outputs:            `absence` with `artype_60`, `bio10`; `presence` (x, y)
- parameters:         none
- choices:            artype_60 (AR-derived fractional peat cover, per comments) used as label source {stated}
- randomness:         none

### B1-41 Band absence candidates by artype_60
- section / script:   pl0_labelNorwayBlock.R:89-100
- inputs:             `absence`
- operation:          `artype_60` NA → "excluded (artype_60 NA)"; `>= 0.5` → "otherpeat"; `< 0.1` → "nonpeat"; otherwise (0.1 ≤ x < 0.5) → "excluded (mixed cell)". Band counts printed (diagnostic).
- outputs:            `banding`
- parameters:         thresholds 0.5 (inclusive, otherpeat) and 0.1 (exclusive, nonpeat) {stated} (:93-94)
- choices:            middle band excluded rather than assigned {stated}
- randomness:         none

### B1-42 Candidate pool and bio10 strata
- section / script:   pl0_labelNorwayBlock.R:102-107
- inputs:             `banding`
- operation:          Keeps rows labelled nonpeat/otherpeat with non-NA `bio10` (NA-bio10 rows dropped without a count); `response = band`; `stratum = findInterval(bio10, 0:25, rightmost.closed = TRUE)` (stratum s = [s−1, s) °C; values <0 → 0, >25 → 26).
- outputs:            `pool`
- parameters:         `BIO10_BREAKS = 0:25` {stated} (functions.R:867)
- choices:            stratification on bio10 (config `PARTITION_AXIS = "bio10"`, config.R:45, not referenced here; bio10 is hard-coded) {stated}
- randomness:         none

### B1-43 Land-use/water screen on the absence pool
- section / script:   pl0_labelNorwayBlock.R:116-124; functions.R:266-296
- inputs:             `pool`; `output/pl0/landuse_screen_250m.tif` (B1-36)
- operation:          `landuse_screen_keep` extracts the 4 bands at (x,y); human = cropland + builtup, nonland = water + nodata (integer %); keep iff both non-NA and human ≤ 50 and nonland ≤ 50. Prints kept/dropped counts. Builds a per-class kept/dropped table (`screen_pool`) and filters `pool` before the draw.
- outputs:            screened `pool`; `screen_pool`
- parameters:         `max_human = 50` [%], `max_nonland = 50` [%] {stated} (functions.R:256-257, defaults at :270-271); comparison `<=` (keep at exactly 50) {stated} (functions.R:282)
- choices:            screen applied to candidate pool before the draw; cells with no screen value dropped {stated}
- randomness:         none

### B1-44 Land-use/water screen on presences
- section / script:   pl0_labelNorwayBlock.R:129-134
- inputs:             `presence`, screen raster
- operation:          Same `landuse_screen_keep` rule on presence cells; appends a "bog" row to the kept/dropped table (`SCREEN_EFFECT`) and filters `presence`. Presences are not filtered on artype_60 or bio10.
- outputs:            screened `presence`; `SCREEN_EFFECT`
- parameters:         same as B1-43 {stated}
- choices:            screen applied to all three classes {stated}
- randomness:         none

### B1-45 Warm-flank threshold and warm strata
- section / script:   pl0_labelNorwayBlock.R:140-147
- inputs:             screened `pool`
- operation:          `warm_threshold = max(pool$bio10)` (absence candidate pool after screen, both classes; presences not included). `warm_strata = which(BIO10_BREAKS[-1] > warm_threshold)`, i.e. all strata whose upper edge exceeds the max — this always includes the stratum that contains the maximum itself, plus all empty strata above it. Printed.
- outputs:            `warm_threshold`, `warm_strata`
- parameters:         none further {inferred from pool}
- choices:            threshold = Norway candidate-pool max bio10 {stated}
- randomness:         none

### B1-46 Absence budget
- section / script:   pl0_labelNorwayBlock.R:151-159
- inputs:             screened `presence`
- operation:          `n_bog = nrow(presence)`; `target = n_bog × 25`; same target for nonpeat and otherpeat.
- outputs:            `targets = c(nonpeat = target, otherpeat = target)`
- parameters:         `ABSENCES_PER_BOG_PER_CLASS = 25` {stated} (functions.R:875); `target` {inferred from n_bog}
- choices:            equal per-class targets, defined per surviving bog cell {stated}
- randomness:         none

### B1-47 Stratified absence draw (water-filling)
- section / script:   pl0_labelNorwayBlock.R:165-169; functions.R:881-950
- inputs:             screened `pool`, `targets`, `warm_strata`
- operation:          Per class: `available` = rows per stratum 1–25 (`tabulate`, strata 0/26 ignored). Floor pass: for each warm stratum that is non-empty, allocate `min(floor(floor(target / n_open) × 0.5), available, remaining)`, where `n_open` = number of non-empty strata. Then water-filling: repeatedly give each stratum with room `min(max(1, floor(remaining / n_room)), room, remaining)` in ascending stratum order until the target is met or all strata exhausted (so leftover single units go to the coolest strata first). Rows drawn per stratum by `sample(idx, alloc[s])` without replacement. Result: per-class total = min(target, available).
- outputs:            `drawn$rows` → `absences` (x, y, response, bio10, stratum); `drawn$allocation` (response, stratum, bio10_from, bio10_to, warm, available, drawn)
- parameters:         `floor_frac = 0.5` {stated} (functions.R:882, :916, default used); `n_strata = 25` {inferred from BIO10_BREAKS}
- choices:            equal-per-stratum allocation (not proportional), with warm-stratum floor {stated}
- randomness:         `sample()` per stratum, seed 42 set at :51 (single global seed; draw order = class order nonpeat, otherpeat, then stratum order)

### B1-48 Assemble the Norway block
- section / script:   pl0_labelNorwayBlock.R:171-184
- inputs:             screened `presence`, `absences`, predictor stack
- operation:          Presences get `response = "bog"`, `bio10` extracted at their cell, and stratum (same `findInterval`); row-bound with the drawn absences; `dataset = "NO"`.
- outputs:            `norway_block` (x, y, response, dataset, bio10, stratum)
- parameters:         none
- choices:            all screened presences kept (no subsampling) {stated}
- randomness:         none

### B1-49 Allocation table and shortfall
- section / script:   pl0_labelNorwayBlock.R:188-203
- inputs:             `drawn$allocation`
- operation:          Prints non-empty strata; writes full allocation table; prints class counts and per-class shortfall (target − drawn) (prints diagnostic).
- outputs:            `output/pl0/no_absence_allocation.csv`
- parameters:         none
- choices:            none
- randomness:         none

### B1-50 Block summary table
- section / script:   pl0_labelNorwayBlock.R:211-229
- inputs:             `n_bog`, `target`, `warm_threshold`, `norway_block$bio10`
- operation:          Writes bog cell count, absences per class, warm-flank threshold (1 d.p.), and min/median/q95/q99/max of bio10 over the final block (presences + drawn absences).
- outputs:            `output/pl0/no_block_summary.csv`
- parameters:         quantiles `0, 0.5, 0.95, 0.99, 1` {stated} (:223)
- choices:            none
- randomness:         none

### B1-51 Write Norway block coordinates
- section / script:   pl0_labelNorwayBlock.R:231-234
- inputs:             `norway_block`
- operation:          Writes CSV.
- outputs:            `output/pl0/no_block_coords.csv` (to later pipeline stages)
- parameters:         none
- choices:            none
- randomness:         none

### B1-52 Allocation plot and fill-rate table {diagnostic}
- section / script:   pl0_labelNorwayBlock.R:236-282
- inputs:             `drawn$allocation`, `warm_strata`
- operation:          Bar chart of available vs drawn per stratum (log10 y, faceted by class); prints the 12 warmest stratum×class rows with fill %.
- outputs:            `output/pl0/no_absence_allocation.png` (8×6 in, 150 dpi)
- parameters:         `head(12)` {stated} (:278)
- choices:            none
- randomness:         none

### B1-53 Screen-effect plot {diagnostic}
- section / script:   pl0_labelNorwayBlock.R:288-307
- inputs:             `SCREEN_EFFECT`
- operation:          Stacked bar of kept/dropped per class with "% dropped" labels.
- outputs:            `output/pl0/no_landuse_screen.png` (7×4.5 in, 150 dpi)
- parameters:         none
- choices:            none
- randomness:         none

---

## Possible defects

1. **CRS assigned by list position, not file name** — pl0_collateLyngstad.R:17-28. `shpfilecrs$file` is never matched against `shpfiles`; correctness depends on `list.files` order matching the tribble order and on exactly 9 files matching. Combined with the unanchored regex `'.shp'` (:11) (also matches e.g. `*.shp.xml`), an extra file would shift or break the CRS assignment. `st_set_crs` also overrides any stored CRS without a check.
2. **Unanchored file patterns** — pl0_collateLyngstad.R:11, :44; pl0_collateLyngstadExtent.R:20. `'.shp'`, `'.dbf'`, `'.gpkg'` are regexes matching anywhere in the name (should be `\\.shp$` etc.).
3. **Raised-bog filter is a substring match** — pl0_collateLyngstad.R:72. `grepl("A", M_TYPE)` keeps any code containing "A" (e.g. composite or other codes with an "A" in them), not only type A; NA types dropped silently.
4. **Dissolve merges distinct bogs and discards attributes** — pl0_collateLyngstad.R:88-92. Adjacent/overlapping bogs (different MYRID, or duplicates across files) become one polygon; duplicates found in B1-08 are never resolved but are absorbed by the union. `st_make_valid` output may include non-polygon parts that `st_cast("POLYGON")` handles poorly.
5. **`lyngstad-polygons` layer is written but not used in this slice** — pl0_collateLyngstad.R:108-112 (contains all mire types). Same for `nib-lyngstad-polygons` / `nib-lyngstad-projects` (pl0_collateLyngstadExtent.R:194-206) and `output/pl0/landuse_parts_index.csv` (pl0_buildLandUseScreen.R:312-316).
6. **Expensive diagnostic with no downstream use** — pl0_collateLyngstad.R:60 (`st_intersection` of all polygons); also `dbfs` (:45-50).
7. **Image numbers not normalised** — pl0_collateLyngstadExtent.R:65, :79, :111. Stripes are leading-zero-normalised but `bildenummer` is not: range-expanded numbers have no leading zeros while polygon `bildenummer` and non-range `number` are raw strings, so "012" vs "12" will not match. Unmatched reference rows are not reported (silent omission from the footprint).
8. **Reference rows silently dropped** — pl0_collateLyngstadExtent.R:58-69, :97. Rows with NA `number` fall through all three filters; rows with NA `stripe_clean` and number "alle" are dropped by `stripe_clean != "alle"`; rows with stripe "alle" but specific numbers end up in `lyngstad_specific` with stripe key "alle" that cannot match. A range with no trailing digits gives NA `end_num` and `seq()` errors.
9. **`col_types = 'ccdcc'` ties a numeric type to one column by position** — pl0_collateLyngstadExtent.R:10, :14. If that column is `stripe` or `number`, leading zeros / "alle" / ranges would be lost to NA. Column order is not visible in code.
10. **Dedup may collapse distinct footprints** — pl0_collateLyngstadExtent.R:141. `distinct(..., .keep_all = TRUE)` on (project, stripe, image) keeps the first geometry if two different footprints share those keys.
11. **Footprint CRS not stated** — pl0_collateLyngstadExtent.R:24-26, :168. NiB gpkgs are bound without a CRS check; the output CRS is whatever the first file has.
12. **Presences not restricted to the survey footprint** — pl0_rasterizePresenceAbsence.R:20-27, :35. Bog cells outside the footprint stay presences (footprint−presence = −1 is ignored).
13. **Absences adjacent to / partly inside bogs** — pl0_rasterizePresenceAbsence.R:35 (comment acknowledges). With `touches = FALSE`, cells partly covered by a bog but with uncovered centre become absences; no buffer.
14. **Rasterisation not masked to valid predictor cells** — pl0_rasterizePresenceAbsence.R:23, :33. `background = 0` over the full extent; cells with NA predictors are carried as presences/absences and only removed later by NA checks/screen (presences: not at all, see 19).
15. **COMMENT≠CODE: "HEAD request"** — pl0_buildLandUseScreen.R:100-102 says tiles are checked by a HEAD request; code (:148) only checks local file existence. Missing tiles (not only all-ocean ones) are skipped with a printed message (:153-159) and their cells become NA → later dropped as "no data" by the screen (silent data loss if a land tile was not downloaded).
16. **COMMENT≠CODE: "verified aligned"** — pl0_buildLandUseScreen.R:55. No alignment check between the `-tap` 250 m lattice and the predictor grid / EU grid exists in code; `target_res = 250` is hard-coded instead of read from the grids.
17. **COMMENT≠CODE: thresholds "at 10% and 50%"** — pl0_buildLandUseScreen.R:263. The screen thresholds used are 50% and 50% (functions.R:256-257); 10% is the artype_60 band edge, unrelated to this raster.
18. **Stale cache** — pl0_buildLandUseScreen.R:232-235. Cached parts are reused whenever the file exists and `force_rebuild = FALSE`, regardless of whether `wc_bands`, version, or resolution changed.
19. **Tile-edge / merge precedence** — pl0_buildLandUseScreen.R:245-261, :285. No `-dstnodata`, so cells beyond a tile's source data in its output extent are 0 (not NA), and edge cells straddling two tiles carry only that tile's partial average; `merge` keeps the first tile's value, so those edge cells can understate fractions (no NA to fall through to the second tile).
20. **Norway domain = AR50 grid bbox** — pl0_buildLandUseScreen.R:93-94, not the predictor grid used in pl0_rasterizePresenceAbsence.R / pl0_labelNorwayBlock.R; coverage is not checked against it.
21. **COMMENT≠CODE: warm strata "empty by construction"** — pl0_labelNorwayBlock.R:163-164 (also :145 "none (by definition)"). `which(BIO10_BREAKS[-1] > warm_threshold)` (:141) always includes the stratum containing the pool maximum (its upper edge > max). So the floor pass in `allocate_across_strata` (functions.R:889-896) is active for that top occupied stratum: it receives a floor of ⌊⌊target/n_open⌋·0.5⌋ before water-filling and then still takes its equal water-filling shares, so it is over-allocated relative to "plain equal-per-stratum water-filling".
22. **`sample()` scalar pitfall** — functions.R:929. When a stratum has exactly one candidate row, `idx` is a single integer n and `sample(idx, 1)` draws from `1:n`, returning an arbitrary row of the class subset (wrong stratum, possible duplicate). Same if any `idx` has length 1 with alloc 1.
23. **Warm threshold definition inconsistent with label** — pl0_labelNorwayBlock.R:140 vs :215. Published as "Norway training max bio10" but computed from the screened candidate absence pool (presences excluded, before the draw), while the adjacent "training bio10 min/…/max" is computed on the drawn block incl. presences (:223).
24. **NA bio10 presences** — pl0_labelNorwayBlock.R:176-179, :223. Presences are not filtered for NA bio10 (or artype_60); an NA would give NA stratum and make `quantile()` (no `na.rm`) error.
25. **Silent drops in pool** — pl0_labelNorwayBlock.R:103 drops NA-bio10 candidates without reporting; functions.R:921 `tabulate(nbins = 25)` silently ignores stratum 0 (bio10 < 0) and 26 (bio10 > 25).
26. **Brittle rename** — pl0_labelNorwayBlock.R:122-123. If no candidate is dropped (or none kept), the `FALSE`/`TRUE` column does not exist after `pivot_wider` and `rename` errors.
27. **Remainder bias in water-filling** — functions.R:900-905. When `remaining < n_room`, `per = 1` and units go to strata in ascending order, so leftover units go to the coolest strata.
28. **Hard-coded values that could come from config** — pl0_labelNorwayBlock.R:50, :54-55 (seed, artype_60 edges, recorded but script-local); `"bio10"` hard-coded (:85, :177) instead of `PARTITION_AXIS` (config.R:45); pl0_buildLandUseScreen.R:55, :60-61, :81-83; pl0_rasterizePresenceAbsence.R:23-24, :33-34; pl0_collateLyngstad.R:17-26, :30, :72. Scripts 1–3 do not call `record_settings`, so their parameters are not in the registry. Plot subtitle threshold text is hard-coded (pl0_labelNorwayBlock.R:301).
29. **Units of artype_60 not checked** — pl0_labelNorwayBlock.R:93-94. Thresholds 0.5/0.1 assume a 0–1 fraction; no range assertion.
30. **Freshness checks unused** — `assert_fresher` (functions.R:12-24) exists but none of these scripts check that upstream inputs (predictor stack, CSVs, screen) are newer than their sources.

Randomness: only B1-47 is stochastic; seed 42 is set (pl0_labelNorwayBlock.R:51). No other script sets a seed or uses randomness.

## Files read and written

Read:
- `data/Lyngstad/rawdata20240212/*.shp` (9 files, names at pl0_collateLyngstad.R:18-26) and `*.dbf`
- Natural Earth Norway polygon via `rnaturalearth::ne_countries(scale = 10)` (package data)
- `data/NiB/lyngstad-tabell3.csv`, `data/NiB/lyngstad-tabell3mangler.csv`
- `data/NiB/**/*.gpkg` (recursive)
- `data/Lyngstad/Lyngstad2016-Fig1.gpkg` layer `searched-orthophoto`
- `data/DMraisedbog.gpkg` layers `lyngstad-MTYPE_A`, `nib-lyngstad-footprint`, `EU_domain`
- `output/predictors_regional_250m_Norway_current_EPSG3035.tif` (scripts 3 and 5)
- `output/ar50_250m_land_EPSG3035.tif`
- `data/ESA_WorldCover/ESA_WorldCover_10m_2021_v200_<tile>_Map.tif`
- `output/pl0/landuse_parts/<tile>_250m.tif` (cached parts)
- `output/pl0/landuse_screen_250m.tif`
- `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv`
- `output/pipeline_settings.csv` (read-modify-write by `record_settings`)
- `R/config.R`, `R/functions.R`

Written:
- `data/DMraisedbog.gpkg` layers `lyngstad-polygons`, `lyngstad-MTYPE_A`, `nib-lyngstad-polygons`, `nib-lyngstad-projects`, `nib-lyngstad-footprint`
- `output/presence_coords_regional.csv`, `output/absence_coords_regional.csv`
- `output/pl0/landuse_parts/<tile>_250m.tif`, temporary `.vrt`/`.tif` (deleted)
- `output/pl0/landuse_screen_250m.tif`
- `output/pl0/landuse_parts_index.csv`
- `output/pipeline_settings.csv`
- `output/pl0/no_absence_allocation.csv`, `output/pl0/no_block_summary.csv`, `output/pl0/no_block_coords.csv`
- `output/pl0/no_absence_allocation.png`, `output/pl0/no_landuse_screen.png`
- directories `output/pl0`, `output/pl0/landuse_parts`, `data/ESA_WorldCover` (created)

Files opened: pl0_collateLyngstad.R, pl0_collateLyngstadExtent.R, pl0_rasterizePresenceAbsence.R, pl0_buildLandUseScreen.R, pl0_labelNorwayBlock.R, config.R, functions.R
