# Reproduction spec from methods.md (Materials and methods, S1 Text, S2 Text)

Conventions: "`r ...`" values are reported by the authors but invisible to me; I write them as `<unseen: name>`.
Line numbers are manuscript line numbers (left of "|").

---

### A-01 Norwegian raised-bog polygons
- section / script:   l. 442-447
- inputs:             NTNU University Museum typical-raised-bog inventory (stereo interpretation of digital aerial photos, 2012-2023), survey database with mire-massif type field; polygon CRS not stated
- operation:          Select mire massifs of mire-massif type "A" (concentric, eccentric, plateau raised bog) and dissolve adjoining polygons into contiguous raised-bog polygons.
- outputs:            `<unseen: n_lyngstad_polygons>` dissolved polygons, total `<unseen: lyngstad_area_km2>` km²; used for presences (A-04), projection summaries (A-35..A-40)
- parameters:
  - mire_massif_type = "A" {stated}
  - included subtypes = concentric, eccentric, plateau {stated}; ridge raised bog (kanthøgmyr, A6) inclusion unresolved (TODO in text) {guessed: include everything coded A*}
  - dissolve rule = polygons that share a boundary or touch (zero tolerance) {guessed}
- choices:            Whether "A" means exact code "A" or all A-subcodes (A1..A6) — picked all A* {guessed}; "adjoining" = touching with zero snapping tolerance {guessed}; reproject to EPSG:3035 before dissolve {guessed}; any de-duplication between overlapping survey years (2012-2023 reports) — union of all {guessed}.
- randomness:         none

### A-02 Survey footprint reconstruction (Norway)
- section / script:   l. 449-454
- inputs:             Aerial-photo (orthophoto) project coverages listed in the survey reports (`<unseen: n_survey_projects>` projects flown 2008-2015); orthophoto-surveyed area given in Lyngstad et al. 2016
- operation:          Union the coverage polygons of the listed orthophoto projects and the 2016 orthophoto-surveyed area to form the area in which survey completeness holds.
- outputs:            Survey footprint polygon, `<unseen: footprint_km2>` km² in southern, eastern, central Norway
- parameters:
  - project flight years = 2008-2015 {stated}
  - n projects = `<unseen>` {stated as value exists}
- choices:            Source of project coverage geometries (e.g., Norge i bilder project boundaries) — guessed national orthophoto project catalogue {guessed}; how the Hedmark 2012 survey, which "has no strip table", was represented {guessed: omitted unless its area is in the 2016 report}; clip to land / Norway boundary {guessed: clip to mainland Norway}; union vs. intersection with survey region boundaries {guessed: union}.
- randomness:         none

### A-03 Norwegian 250 m grid and cell assignment
- section / script:   l. 456-457
- inputs:             A-01 polygons, A-02 footprint
- operation:          Build a 250 m grid in EPSG:3035 over Norway; a cell is raised-bog presence if its centre is inside a raised-bog polygon; an absence candidate if its centre is inside the footprint but not inside a polygon.
- outputs:            Norwegian presence cells (`<unseen: fr("raised bog","Norway")>`), Norwegian absence-candidate cells
- parameters:
  - CRS = EPSG:3035 {stated}
  - resolution = 250 m {stated}
  - membership rule = cell centre in polygon {stated}
  - grid origin = aligned to multiples of 250 m in EPSG:3035 (EEA reference grid style) {guessed}
- choices:            Grid alignment/extent {guessed as above}; whether presence cells outside the survey footprint are kept as presences {guessed: kept — text restricts only absences to the footprint}; land boundary for "Norway" (mainland vs. incl. islands) {guessed: mainland + coastal islands within the 250 m land mask}.
- randomness:         none

### A-04 European domain for absences (and 5 km working grid)
- section / script:   l. 461, 470-471, 875
- inputs:             Region IV boundary (typical raised bog region, Tanneberger et al. 2021); EU-27 boundaries; European Peatland Map 2025 country coverage; extent of climate data; Norway boundary
- operation:          Domain = region IV ∩ EU-27 ∩ EPM country coverage ∩ climate-data extent, minus Norway. A 5 km working grid is used to define the domain and the temperature strata.
- outputs:            Domain `<unseen: sum(dom$area_km2)>` km² in `<unseen: nrow(dom)>` countries; 250 m European cell universe inside the domain
- parameters:
  - working grid = 5 km {stated} (CRS: EPSG:3035 {guessed})
  - modelling grid = 250 m EPSG:3035 {inferred from l. 456 + "250 m grid" l. 489}
- choices:            Digital source of region IV boundary {guessed: digitised from Tanneberger et al. 2021 map}; EU-27 boundary dataset (GISCO, resolution) {guessed: GISCO 1:1M}; "extent of our climate data" — which layers and how defined {guessed: cells where all 32 climate predictors are non-NA}; how a 5 km domain is transferred to 250 m (250 m cell centre in a domain 5 km cell, or vector intersection) {guessed: vector intersection, 250 m cell centre inside}.
- randomness:         none

### A-05 European raised-bog presences (Natura 2000 + EVA)
- section / script:   l. 461-468, 874-875
- inputs:             Natura 2000 vector (version 2021 rev. 1, EEA 2022; revision unresolved) with habitat table; European Vegetation Archive plots classified to EUNIS Q11; region IV
- operation:          Select Natura 2000 sites with habitat 7110 or 7120, data quality "good", representativity ≠ "D", within region IV. Sites < 1 km² are used as presence polygons; sites ≥ 1 km² are used only via EVA plots of EUNIS Q11 inside them, each plot becoming a presence point. Large sites without a plot are discarded.
- outputs:            `<unseen: n_eu_presence_geometries>` geometries = `<unseen>` small polygons + `<unseen>` plot points; converted to 250 m presence cells
- parameters:
  - habitat codes = 7110, 7120 {stated}
  - site area threshold = 1 km² (smaller used directly) {stated}
  - data quality = "good" (code "G") {stated/inferred code}
  - representativity excluded = "D" {stated}
  - EUNIS habitat for plots = Q11 {stated}
  - polygon → cell rule = cell centre in polygon {guessed, by analogy with l. 457}
  - point → cell rule = cell containing the point {guessed}
- choices:            "Site area" = polygon area or SITE area field {guessed: polygon area in EPSG:3035}; "within region IV" = site intersects vs. centroid inside vs. fully inside {guessed: centroid inside}; quality/representativity filters applied to the 7110/7120 habitat record (either code qualifying) {guessed}; small polygons that contain no 250 m cell centre (cell = 0.0625 km²) — guessed: assign the cell containing the polygon centroid; EVA plot filters (location uncertainty, sampling date, EUNIS expert-system version) {guessed: none beyond Q11 assignment}; multiple plots / polygon+plot in same 250 m cell — guessed: deduplicate to one presence cell; overlapping site polygons — guessed: union.
- randomness:         none

### A-06 Norwegian absence labels from AR50
- section / script:   l. 486-487, 877
- inputs:             NIBIO AR50 (version unknown), class 60 (myr); A-03 absence candidates
- operation:          Rasterise AR50 at 50 m, aggregate to the fraction of each 250 m cell mapped as peatland; label ≥ 0.5 as other peatland, < 0.1 as non-peat, exclude 0.1-0.5 and cells without AR50 value.
- outputs:            Norway candidates: non-peat 1.32 million, other peatland 61,850, mixed 177,860 (excluded), no AR50 197,190 (excluded), before land-use screen
- parameters:
  - AR50 peat class = 60 {stated}
  - rasterisation resolution = 50 m {stated}
  - other_peat threshold = fraction ≥ 0.5 {stated}
  - non_peat threshold = fraction < 0.1 {stated}
  - rasterisation rule = 50 m cell centre in polygon {guessed}
  - 50 m grid nested in the 250 m EPSG:3035 grid (5×5) {guessed}
- choices:            Fraction denominator = all 25 sub-cells or only sub-cells with AR50 value {guessed: all 25; cells with zero AR50 coverage → "without AR50 value"}; a cell partly without AR50 value — guessed: fraction over covered sub-cells; whether raised-bog polygon neighbourhood is masked in Norway as in Europe (A-08) {guessed: no, text gives none}.
- randomness:         none

### A-07 European absence labels from European Peatland Map 2025
- section / script:   l. 489-492
- inputs:             European Peatland Map 2025 (native CRS/resolution not stated); A-04 domain
- operation:          Resample EPM by majority to the 250 m grid; category 0 → non-peat, 1 → other peatland, 2 (soil mosaic) excluded; cells outside mapped countries excluded.
- outputs:            Labelled European 250 m candidate cells; domain shares `<unseen>` non-peat / peat-dominated / soil mosaic
- parameters:
  - resampling = majority (mode) {stated}
  - category map: 0 = non-peat, 1 = other peatland, 2 = excluded {stated}
- choices:            Tie-breaking in majority {guessed: lowest category}; whether EPM is first rasterised (if vector) and at what resolution {guessed: rasterise at 50 m then mode to 250 m}; treatment of NA sub-cells in the mode {guessed: ignored}.
- randomness:         none

### A-08 European raised-bog exclusion mask
- section / script:   l. 493
- inputs:             All Natura 2000 raised-bog and blanket-bog sites (any quality); raised-bog and blanket-bog vegetation plots; EPM "bog" peatland polygons
- operation:          Rasterise all three sources, dilate by one 250 m cell, remove masked cells from the European absence-candidate pool (presences are not removed).
- outputs:            Mask covering `<unseen: mask share of domain>` of domain; reduced European candidate pool
- parameters:
  - Natura habitat codes = 7110, 7120 (raised) and 7130 (blanket) {guessed; text says "raised-bog and blanket-bog sites"}
  - plot EUNIS codes = Q11 (raised bog), Q12 (blanket bog) {guessed}
  - dilation = 1 cell {stated}; neighbourhood = 8-connected (queen) {guessed}
  - rasterisation = any touch {guessed, "deliberately generous"}
- choices:            Whether 7140/other codes count; whether the mask applies to the whole Natura site polygon (all cells) {guessed: yes}; which EPM attribute identifies "bog" polygons {guessed: peat-type attribute = bog}; whether Norway candidates are masked analogously {guessed: no}.
- randomness:         none

### A-09 Land-use and water screen (both blocks, all classes)
- section / script:   l. 495-498
- inputs:             ESA WorldCover 2021 (10 m); all candidate cells (presences and absences) of both blocks
- operation:          For each 250 m cell compute area share of cropland + built-up and of water + unmapped; drop the cell if either share > 50%.
- outputs:            Screened presence and absence candidate pools (~2% Norwegian and ~5% European raised-bog cells removed)
- parameters:
  - WorldCover year = 2021 (v200) {stated year; version inferred}
  - human share = cropland (40) + built-up (50) {stated classes; codes inferred}
  - water share = permanent water (80) + unmapped (no-data, 0) {stated classes; codes guessed}
  - threshold = > 0.5 (strict) {stated}
- choices:            Whether "water" includes herbaceous wetland (90) or snow/ice (70) {guessed: no}; how 10 m EPSG:4326 pixels are allocated to EPSG:3035 cells (pixel-centre counting vs. area-weighted reprojection) {guessed: pixel-centre counting}; whether sea outside the WorldCover tiles counts as "unmapped" {guessed: yes}; order relative to A-08 mask and A-10 draw {inferred: before draw}.
- randomness:         none

### A-10 Climate-stratified absence draw
- section / script:   l. 500-505, 875
- inputs:             Screened candidate pools per block × absence class; current bio10 per cell; number of screened raised-bog cells per block
- operation:          For each block and each absence class draw 25 × (raised-bog cells in that block) absences, spread as evenly as possible across 1 °C bio10 strata; strata with too few candidates are taken in full and the remainder redistributed; in Europe, strata warmer than the warmest Norwegian training cell are guaranteed a minimum share first.
- outputs:            Pooled three-class training frame of `<unseen: n_all>` cells (S/tbl-frame)
- parameters:
  - absence ratio = 25 per raised-bog cell per absence class per block {stated}
  - stratum width = 1 °C of bio10 {stated}
  - stratum edges = integer °C (floor(bio10)) {guessed}
  - bio10 for strata = from 5 km working grid {stated l. 875 "used only to define ... the temperature strata"} vs 250 m value {ambiguous; picked 5 km value of the cell's 5 km parent}
  - warm-stratum minimum share = `<not given>` {guessed: 10% of the class total for the block}
  - reference "warmest Norwegian training cell" = `<unseen: no_train_bio10_max>` °C
  - sampling = without replacement {guessed}
- choices:            Which cells define "warmest Norwegian training cell" (raised bog only vs. any class) {guessed: max bio10 over Norwegian training cells of all classes after the draw, which is circular — picked Norwegian raised-bog cells}; strata range = all strata present in the candidate pool {guessed}; "as evenly as possible" = equal counts per non-empty stratum with iterative water-filling redistribution {guessed}; presence counts used = after screen {inferred}; does the minimum warm share apply to Norway too {guessed: Europe only}.
- randomness:         random sampling within strata; seed not stated {guessed: set.seed(1)}

### A-11 Climate predictors (CHELSA V2.1 + BIOCLIM+)
- section / script:   l. 509-511, 516-517
- inputs:             CHELSA V2.1, 30 arc-second; 19 bioclim + 13 BIOCLIM+ variables; 1981-2010; 2071-2100 GFDL-ESM4 SSP1-2.6 and SSP3-7.0
- operation:          Obtain 32 climate layers for current and two future scenarios.
- outputs:            32 × 3 climate layers
- parameters:
  - n climate predictors = 32 {stated}
  - bioclim = bio1-bio19 {stated}
  - BIOCLIM+ (13) = gdd and growing days, growing-season length, temperature, precipitation, frost frequency, snow cover, productivity {stated families}; exact list guessed: gdd0, gdd5, gdd10, ngd0, ngd5, ngd10, gsl, gst, gsp, fcf, scd, npp, + one of (gdgfgd/gddlgd or swe) {guessed}
  - current = 1981-2010 {stated}; future = 2071-2100 {stated}
  - GCM = GFDL-ESM4 only {stated}
  - scenarios = SSP1-2.6, SSP3-7.0 {stated}
- choices:            Exact 13 BIOCLIM+ variables and thresholds (in S1 Table, not available) {guessed}.
- randomness:         none

### A-12 Predictor extraction / resampling and no-data handling
- section / script:   l. 514, 879-882
- inputs:             Native 30" climate and palaeoclimate grids (A-11, A-14)
- operation:          Norway: project native grids to the 250 m EPSG:3035 grid (training and projection surface). Europe: no surface; extract values at 250 m cell centres by bilinear interpolation from native grids. Set threshold-undefined growing-degree, growing-season-temperature and snow variables to 0 where all other layers have data. Mask gsp no-data code before resampling and abort if any value implies gsp > 100,000 mm.
- outputs:            Predictor table for training cells; Norwegian 250 m predictor stacks for current, SSP1-2.6, SSP3-7.0
- parameters:
  - interpolation = bilinear (both blocks) {stated l. 514, 880}
  - zero-fill variables = growing-degree (gdd*), growing-season temperature (gst), snow (scd, …) {stated families; exact list guessed}
  - gsp sanity cap = 100,000 mm {stated}
  - gsp no-data code = `<not given>` {guessed: the large integer fill value in the file, e.g. 65535 after scale}
- choices:            Whether zero-fill is applied before or after resampling {guessed: before, on native grid}; whether the gdd fill also covers ngd/gsl {guessed: yes for ngd*, gsl}; scale/offset handling of CHELSA integer files {guessed: apply documented scale/offset}; handling of bilinear interpolation at coast where neighbours are NA {guessed: terra default — NA if any neighbour NA}.
- randomness:         none

### A-13 Terrain predictors
- section / script:   l. 512, 880, 883
- inputs:             Norway: Kartverket DTM50 (50 m); Europe: AWS terrain tiles via elevatr at ~90 m
- operation:          Aggregate elevation to 250 m and compute slope at 250 m; Europe: build a 250 m European terrain raster after aggregation, then compute slope and read values at cell centres.
- outputs:            elevation, slope (2 predictors)
- parameters:
  - resolution = 250 m {stated}
  - elevatr resolution ≈ 90 m {stated}; zoom level `<not given>` {guessed z = 10}
  - aggregation = mean {guessed}
  - slope unit / algorithm = degrees, terra::terrain 8-neighbour {guessed}
- choices:            Aggregation function {guessed}; whether DTM50 is resampled (bilinear) or aggregated (factor 5) {guessed: aggregate mean 5×5 after alignment}; whether European terrain values are bilinear-extracted at cell centres or read from the cell {guessed: read from aligned 250 m cell}.
- randomness:         none

### A-14 Palaeoclimate (static) predictors
- section / script:   l. 513, 879
- inputs:             CHELSA-TraCE21k (30")
- operation:          Derive nine variables summarising time since deglaciation and long-term climate history; identical across scenarios.
- outputs:            9 static predictors
- parameters:
  - n palaeo predictors = 9 {stated}
  - definitions = `<not given>` (S1 Table) {guessed: time since deglaciation + e.g. Holocene mean/min/max bio1, bio10, bio12, LGM bio1, bio12, climate-change velocity …}
- choices:            All nine definitions, time windows and summary statistics {guessed}.
- randomness:         none

### A-15 Model-free Q1: future bio10 of Norwegian raised-bog cells vs. training data
- section / script:   l. 519-528
- inputs:             Norwegian raised-bog training cells (`<unseen>`); their SSP3-7.0 2071-2100 bio10; pooled training frame current bio10
- operation:          Compare the future bio10 of Norwegian bog cells with the bio10 distribution of the training data.
- outputs:            Distribution/summary of where future bio10 lies relative to training bio10 (used in Results; also states domain covers Norway's projected bio10 range, l. 471)
- parameters:
  - scenario = SSP3-7.0 {stated}
- choices:            Form of comparison (quantiles of future bio10 against training-bog and training-all bio10; share beyond warmest training bog) {guessed}; training data = full pooled frame or bog cells only {guessed: both reported}.
- randomness:         none

### A-16 Model-free Q2: occupancy (prevalence) grid
- section / script:   l. 529-532
- inputs:             Pooled training frame (current bio10, current gsp, class); Norwegian bog cells' SSP3-7.0 bio10 and gsp
- operation:          Cross-tabulate training cells into a 4 × 3 grid of bio10 × gsp, report the observed prevalence of raised bog in each grid cell and the share of future Norwegian raised-bog cells falling there; report gsp shift in SD units.
- outputs:            Prevalence table; share of future bog cells per bin; `<unseen: shift("gsp")>`
- parameters:
  - bio10 bins = < 14, 14-16, 16-18, > 18 °C {stated}
  - gsp bins = < 500, 500-650, > 650 mm {stated}
  - boundary closure = [14,16), [16,18) etc. {guessed}
  - prevalence = n_bog / n_all training cells in bin {guessed}
  - shift = (mean future − mean current gsp) / SD current gsp over Norwegian bog cells {guessed}
- choices:            Whether prevalence is computed in the pooled frame (whose prevalence is set by the 25:1 design) or reweighted {guessed: raw pooled frame}; reference population for "current spread" of gsp {guessed: Norwegian raised-bog cells}; whether training cells are pooled across blocks {guessed: yes}.
- randomness:         none (inherits draw from A-10)

### A-17 Climate-history sites: 250 m bog cells → 30" pixels
- section / script:   l. 540, 891-892
- inputs:             Norwegian raised-bog cells (250 m); CHELSA 30" grid (EPSG:4326)
- operation:          Map each bog cell to the 30" pixel containing it; distinct pixels are the unit of analysis; read future bio10, bio12 (2071-2100, GFDL-ESM4, both SSPs) and current 1981-2010 from native CHELSA at those pixels.
- outputs:            `<unseen: ch_n_pixels>` pixels with current and future bio10, bio12
- parameters:
  - mapping = cell centre transformed to EPSG:4326, pixel containing it {guessed}
- choices:            Mapping rule {guessed}; pixel weighting when reporting shares (unweighted pixels vs. weighted by number of bog cells) {guessed: unweighted pixels, per "unit of analysis"}.
- randomness:         none

### A-18 TraCE21k past climate at pixels
- section / script:   l. 543, 545, 894-897
- inputs:             CHELSA-TraCE21k centennial slices 10 ka-present (bio10, bio12; bio18, bio06 for sensitivities), Norway window, ages b2k
- operation:          For each slice compute anomaly vs. the youngest slice (1900-1990): bio10 difference, bio12 ratio; apply to the pixel's CHELSA 1981-2010 climate (add / multiply); then subtract the Berkeley Earth offset (A-20) from bio10.
- outputs:            Per pixel × slice past bio10, bio12 (and bio18, bio06)
- parameters:
  - slice step = 100 yr {stated "centennial"}
  - range = 10 ka to present {stated}
  - reference slice = youngest (1900-1990) {stated}
  - bio10 anomaly = difference {stated}; bio12 anomaly = ratio {stated}
  - age convention = b2k treated as cal BP (50-yr offset ignored) {stated}
  - bio18 anomaly = ratio {guessed}; bio06 = difference {guessed}
- choices:            Whether the offset is also subtracted from the youngest slice {inferred: "every past bio10 value"}; how ratios are handled where the youngest slice is 0 {guessed: not relevant in Norway}.
- randomness:         none

### A-19 EPOCH-2 past climate at pixels
- section / script:   l. 544, 899-903
- inputs:             EPOCH-2 (Mauri et al. 2015): JJA temperature and annual precipitation anomalies, 1° grid, 12 slices 12-1 ka plus 100 cal BP reference
- operation:          Bilinearly interpolate anomalies to pixels; add JJA anomaly to bio10 and precipitation anomaly (mm d⁻¹ × 365) to bio12, floor bio12 at 1 mm; subtract Berkeley Earth offset from bio10; no interpolation between slices.
- outputs:            Per pixel × slice past bio10, bio12
- parameters:
  - slices = 12, 11, …, 1 ka and 0.1 ka {stated}
  - interpolation = bilinear {stated}
  - precipitation conversion = × 365 {stated}
  - bio12 floor = 1 mm {stated}
- choices:            Ages of slices: point ages or millennial window centres {guessed: point ages}; standard error not used {stated}.
- randomness:         none

### A-20 Baseline offsets (Berkeley Earth)
- section / script:   l. 545-546, 905-907
- inputs:             Berkeley Earth gridded land temperature, 1°, monthly
- operation:          At each pixel, D = mean JJA temperature 1981-2010 minus mean JJA 1900-1990 (TraCE) or 1850-1900 (EPOCH-2); subtract D from every past bio10 value of that record.
- outputs:            D_trace (median `<unseen>`), D_epoch2 (median `<unseen>`) per pixel
- parameters:
  - season = June-August {stated}
  - periods = 1981-2010 vs 1900-1990 / 1850-1900 {stated}
- choices:            Berkeley Earth product (Land TAVG gridded, absolute or anomaly + climatology) {guessed: Land_and_Ocean? picked Land TAVG 1°}; value at pixel = nearest 1° cell or bilinear {guessed: bilinear}; missing months handling {guessed: na.rm}.
- randomness:         none

### A-21 Deglaciation per pixel
- section / script:   l. 549, 909-911
- inputs:             CHELSA-TraCE21k ice-free-land layer
- operation:          A pixel's deglaciation age = first slice at which the pixel is ice-free land; slices older than that are excluded from its past. Pixels with no ice-free date (coastal Helgeland) contribute only their present-day slice.
- outputs:            Deglaciation age per pixel; `<unseen: ch_n_no_icefree>` pixels without date
- parameters:
  - definition = oldest slice after which the pixel remains ice-free continuously {guessed}
- choices:            Whether "ice-free land" also requires being above sea level (isostasy) {guessed: as the layer encodes}; same deglaciation used for EPOCH-2 {guessed: yes}; "present-day slice" = youngest record slice (TraCE 1900-1990; EPOCH-2 100 BP) {guessed}.
- randomness:         none

### A-22 Pooled-hull precedent test, t0 sweep
- section / script:   l. 549-555, 913-915
- inputs:             A-18/A-19 pasts; A-21; A-17 futures (SSP1-2.6, SSP3-7.0)
- operation:          For each t0 in 0-10 ka (0.5 ka steps), each pixel's past = its slices younger than t0 and younger than deglaciation; pool all pixels' pasts; convex hull in bio10 × bio12; a pixel's future is unprecedented if outside the hull; report the share of pixels unprecedented as a function of t0, per record and scenario.
- outputs:            Share-unprecedented curves; plausible band `<unseen: ch_t0_band_lo-hi>` ka, outer `<unseen: ch_t0_outer_lo-hi>` ka
- parameters:
  - t0 grid = 0, 0.5, …, 10 ka {stated}
  - space = bio10 (°C) × bio12 (mm), unscaled {guessed; hull is affine-invariant so scaling doesn't matter}
  - "younger than t0" = slice age ≤ t0 {guessed}
  - boundary points = inside {guessed}
- choices:            Inclusion of the t0 slice itself; what the window holds at t0 = 0 (youngest slice only) {guessed}; for EPOCH-2 at t0 < 1 ka only the 0.1 ka slice {inferred}; share denominator = pixels {guessed}.
- randomness:         none

### A-23 Climate-history sensitivities and reference hull
- section / script:   l. 917-919
- inputs:             As A-22; pooled training raised-bog cells (Norway + Europe) current bio10, bio12
- operation:          (i) reference hull of today's raised-bog training cells; (ii) hull with uncorrected TraCE21k (no anomaly, no offset); (iii) bio18 instead of bio12 (TraCE only); (iv) 95% HDR of a KDE in place of hull; (v) per pixel, future bio10 > max of own past bio10, with median exceedance; (vi) bio06 reported.
- outputs:            S7 Table
- parameters:
  - HDR level = 95% {stated}
  - KDE bandwidth/kernel = Gaussian, plug-in bandwidth (ks::Hpi) on standardised axes {guessed}
- choices:            KDE implementation, scaling, grid {guessed}; t0 used for sensitivities (presumably the plausible band) {guessed}; bio06 measure (hull? per-pixel min?) {guessed: per-pixel exceedance analogous to (v)}; training-cell values for reference hull from 250 m bilinear values {guessed}.
- randomness:         none

### A-24 Production random forest
- section / script:   l. 564-570, 611
- inputs:             Pooled training frame (A-10) with 43 predictors (A-11..A-14), class label; data block excluded
- operation:          Fit one randomForestSRC classification forest, 1,000 trees, each grown on a class-balanced bootstrap sample; predicted class = argmax of the three class probabilities.
- outputs:            Production forest; class-probability scores
- parameters:
  - ntree = 1000 {stated}
  - sampling = class-balanced bootstrap (Chen et al. "balanced random forest") {stated}
  - per-class sample size = n of the smallest class (raised bog) {guessed}
  - with replacement = yes for absence classes {guessed}; text implies raised-bog cells are out-of-bag rarely ("nearly every raised-bog cell into every tree") → guessed: rfsrc(samptype = "swor"?) — picked sampsize per class = n_bog, swr
  - mtry = randomForestSRC default for classification = ceil(sqrt(43)) = 7 {inferred from "default"}
  - nodesize = randomForestSRC classification default (1) {inferred from "default"; version-dependent}
  - splitrule = gini (default) {guessed}
  - decision = argmax {stated}
  - block variable as predictor = no {stated}
- choices:            Exact rfsrc implementation of balanced sampling (case.wt vs sampsize/samptype; imbalanced() is two-class only) {guessed}; tie-break in argmax {guessed: first class}.
- randomness:         bootstrap and split-candidate sampling; seed not stated {guessed}

### A-25 bio10 partitions
- section / script:   l. 576-578
- inputs:             Training frame current bio10 (250 m)
- operation:          Sort raised-bog cells by bio10 and cut into 5 equal groups; cut points midway between the max of group k and min of group k+1; all other cells assigned by these cuts with open-ended outer partitions.
- outputs:            Partition id 1-5 for every training cell (S2 Table); `<unseen: part$n_bog[1]>` bogs per group
- parameters:
  - k = 5 {stated}
  - cut = midpoint between adjacent bog groups {stated}
- choices:            Handling of n_bog not divisible by 5 and of tied bio10 values at a cut {guessed: ntile-like assignment, ties split by order}; cut closure (≤ vs <) {guessed}.
- randomness:         none (unless ties broken randomly)

### A-26 Leave-one-partition-out CV
- section / script:   l. 580-581
- inputs:             A-25 partitions; learner as A-24
- operation:          Train on 4 partitions, predict the 5th; 5 folds.
- outputs:            Held-out class probabilities; fold skill = estimate of production skill
- parameters:
  - folds = 5 {stated}
  - learner = same as A-24 (1000 trees, balanced) {stated "same learner"}
- choices:            Per-fold balancing uses the fold's own minority-class size {guessed}.
- randomness:         forest seeds per fold not stated {guessed}

### A-27 Pairwise CV
- section / script:   l. 582-584
- inputs:             A-25 partitions
- operation:          Train on one partition, test on each of the other four (20 train-test pairs).
- outputs:            Held-out predictions used for skill curves and DI threshold
- parameters:
  - pairs = 20 {stated}
- choices:            Whether one forest per training partition (5 forests) predicts its 4 test partitions, or 20 separate fits {guessed: 5 fits, 20 scored pairs — text says "several independently fitted models" per bin}.
- randomness:         seeds not stated {guessed}

### A-28 Skill metrics
- section / script:   l. 586-587
- inputs:             Held-out predictions (A-26, A-27)
- operation:          Per fold: macro AUC = mean of 3 one-vs-rest AUCs; raised bog recall, FPR (share of non-bog cells predicted bog), one-vs-rest AUC; per-class recall, G-mean, split by block (S3 Table).
- outputs:            Fold-level skill tables
- parameters:
  - macro AUC = unweighted mean of one-vs-rest AUCs {stated}
  - G-mean = geometric mean of the three per-class recalls {guessed}
- choices:            Summary across folds (mean, median, range) {guessed: mean and range}; AUC implementation (Mann-Whitney) {guessed}.
- randomness:         none

### A-29 Signed-offset skill curves
- section / script:   l. 591-598
- inputs:             Pairwise-arm held-out predictions; training-partition raised-bog bio10
- operation:          For each held-out cell, offset = bio10 − median bio10 of raised bogs in that fold's training set; bin into 8 bins with equal numbers of held-out raised-bog cells (~800 each); compute skill per bin; 95% CI by cluster bootstrap over the 20 folds (500 resamples).
- outputs:            Per-bin recall, FPR (and possibly AUC) with CIs; bin edges used in A-33
- parameters:
  - n bins = 8 {stated}
  - bog cells per bin ≈ 800 {stated}
  - bootstrap = resample 20 folds with replacement, 500 resamples {stated}
  - CI = 2.5/97.5 percentiles {guessed}
- choices:            Bin edges from quantiles of held-out bog offsets (pooled over 20 pairs; each bog counted up to 4 times) {guessed}; non-bog cells binned by the same edges, outer bins open {guessed}; which metrics per bin {guessed: recall, FPR, bog AUC}; whether any curve is "fitted" (smoother) or bins are reported as is {guessed: bins, no smoother}; how a bin with zero bogs in a bootstrap replicate is handled {guessed: NA dropped}.
- randomness:         bootstrap; seed not stated

### A-30 Dissimilarity index and applicability threshold
- section / script:   l. 602-607
- inputs:             32 climate predictors; production-fit variable importance; training frame; pairwise held-out cells
- operation:          Standardise predictors (training mean/SD) and weight by production-fit importance; DI = Euclidean distance to nearest training cell / mean distance between training cells; weights and standardisation frozen and reused for folds and projection; threshold = Tukey upper fence of pairwise-arm held-out DIs.
- outputs:            DI for held-out and projected cells; threshold
- parameters:
  - predictors = 32 climate only {stated}
  - threshold = Q3 + 1.5 × IQR {stated "Tukey upper fence"}
  - static importance share = `<unseen: static_share>`
  - importance type = rfsrc permutation VIMP for the overall (all-class) error {guessed}
- choices:            Negative importances (set to 0) {guessed}; mean inter-training distance: all pairs vs subsample (n_all large) {guessed: random subsample of 10,000 cells}; in CV, nearest neighbour searched in that fold's training partition, normaliser from the fold's or the production training set {guessed: fold training set's nearest neighbour, production mean distance}; whether the fence is over all 80 held-out partition-sets pooled {guessed: pooled}.
- randomness:         subsample for mean distance if used; seed not stated

### A-31 Projection over Norway
- section / script:   l. 611-612
- inputs:             Production forest; Norwegian 250 m stacks (current, SSP1-2.6, SSP3-7.0)
- operation:          Predict three class probabilities for every 250 m land cell of mainland Norway under current and each future climate.
- outputs:            Class-probability layers (current, SSP1-2.6, SSP3-7.0) and argmax class maps
- parameters:
  - extent = mainland Norway land cells {stated}
- choices:            Land mask source {guessed: cells with complete predictors inside mainland Norway boundary}; whether land-use screen is applied to the projection {guessed: no}; whether training cells get OOB or in-bag predictions in the maps {guessed: in-bag production predictions, except A-33}.
- randomness:         none (fixed forest)

### A-32 Polygon-level change summaries and scenario comparison
- section / script:   l. 613-614
- inputs:             A-31 layers; A-01 polygons
- operation:          Per polygon, mean of each probability layer over its cells, predicted class before/after, change in raised-bog score; track polygons predicted raised bog today to their class under each scenario (S6 Table at cell level).
- outputs:            Polygon table; transition counts per scenario
- parameters:
  - polygon cells = 250 m cells whose centre lies in the polygon {inferred from l. 457}
- choices:            Polygon predicted class = argmax of polygon-mean probabilities vs. majority of cell classes {guessed: argmax of means}; polygons with no cell centre {guessed: dropped}.
- randomness:         none

### A-33 Strict criterion and OOB reference forest
- section / script:   l. 616-623
- inputs:             Training frame; same settings as A-24
- operation:          Fit a second forest (same data/settings, `<unseen: cal_ref$ntree>` trees) to obtain OOB raised-bog scores at Norwegian raised-bog cells under current climate; reference = 10th percentile of these; a cell/polygon is still suitable if its future score ≥ reference. Same OOB scores used to compare the present-day map with the survey footprint.
- outputs:            ref_p10 (`<unseen>`); persistence under lenient and strict criteria (S8 Table), dependence on the cut
- parameters:
  - percentile = 10th {stated}
  - reference set = mapped Norwegian raised-bog cells {stated "mapped raised bogs"}
  - OOB rate of bog cell = `<unseen: bog_oob_rate>`; OOB trees per bog ≈ `<unseen>`
- choices:            Percentile over cells vs polygons {guessed: cells}; strict test applied to cell scores or polygon-mean scores {guessed: both, polygon-level as headline}; range of cuts explored in S8 {guessed: 5th-25th}; quantile type {guessed: R type 7}; present-day vs footprint comparison metric (recall/precision of predicted bog cells inside footprint) {guessed}.
- randomness:         second forest seed not stated

### A-34 Per-cell reliability layers
- section / script:   l. 625
- inputs:             Projected cells; production training-bog median bio10 (`<unseen: axis_ref_bio10>`); A-29 bins; A-30
- operation:          For each projected cell and scenario compute signed bio10 offset from the production training-bog median, DI, and recall/FPR interpolated from offset bins; cells beyond last bin inherit its values; flag cells with DI > threshold.
- outputs:            Reliability maps
- parameters:
  - reference median = median bio10 of all (NO+EU) training raised-bog cells {inferred}
  - interpolation = linear between bin centres (median offset of bin's bog cells) {guessed}
- choices:            Bin "position" used for interpolation {guessed}; cells below the first bin {guessed: inherit first bin}.
- randomness:         none

### A-35 Persisting vs lost polygons under SSP1-2.6
- section / script:   l. 629-631
- inputs:             Polygons predicted raised bog today; their SSP1-2.6 class; polygon-mean predictors
- operation:          Compare polygons still raised bog (`<unseen>`) with polygons becoming non-peat (`<unseen>`) (other-peat dropped); single-predictor AUC; cross-validated AUC of a balanced RF (500 trees) on each predictor set (gdd10; current climate; future climate; change; static), with spatial-block CV from complete-linkage clustering of centroids cut at `<unseen: PS_KM>` km; read separation at the largest blocks.
- outputs:            AUC table per predictor and per set × block size
- parameters:
  - ntree = 500 {stated}
  - sets = gdd10; current 32 climate; future 32 climate (SSP1-2.6); change = future − current; static = 2 terrain + 9 palaeo {stated families; composition inferred}
  - clustering = complete linkage on centroid distances {stated}; cut heights = `<unseen>` km
- choices:            Single-predictor AUC direction (max(AUC, 1−AUC)) {guessed}; CV scheme over blocks (leave-one-block-out vs k-fold of blocks) {guessed: leave-one-block-out, pooled OOF AUC}; "change" as difference (ratio for precipitation?) {guessed: difference}; balanced sampling as A-24 {guessed}.
- randomness:         RF; seed not stated

---

## Questions I would have to ask the authors

1. **l. 502-504, 875 – absence draw details** {changes results}: Is the number drawn 25 × (screened raised-bog cells in that block), per class, per block? Are strata built on 250 m bio10 or on the 5 km working grid (l. 875 says the 5 km grid defines "the temperature strata")? Integer-°C stratum edges? What is the guaranteed "minimum share" for warm strata, does it apply to Norway, and which cells define "the warmest Norwegian training cell" (bogs only or all classes — the latter is circular)? Seed?
2. **l. 564 – balanced sampling implementation** {changes results}: Exactly how was class balancing done in randomForestSRC (sampsize per class, with/without replacement, case.wt)? The text implies raised-bog cells are almost never OOB, which is inconsistent with a standard with-replacement bootstrap of n_bog per class. What per-class sample size?
3. **l. 566 – defaults** {changes results}: randomForestSRC version and the resulting mtry, nodesize, nsplit, splitrule (defaults changed across versions; nsplit = 10 random splits by default is itself stochastic).
4. **l. 509-513 / S1 Table – predictor list** {changes results}: Exact 13 BIOCLIM+ variables (which gdd/ngd thresholds, gsl/gst/gsp definitions, fcf, scd, npp, swe?) and the definitions of the nine CHELSA-TraCE21k palaeo predictors.
5. **l. 461-468 – European presence rules** {changes results}: Natura 2000 revision; whether "< 1 km²" is polygon area or the SITE area field; how "within region IV" is decided; how a small polygon becomes 250 m cells (centre-in, any touch; what if no centre falls inside); EVA plot filters (location accuracy, date, EUNIS expert-system version); deduplication of multiple plots per cell; does quality/representativity refer to the 7110/7120 habitat record?
6. **l. 493 – European exclusion mask** {changes results}: Exact habitat codes (7130? 7140?), EUNIS plot codes (Q11, Q12?), the EPM attribute identifying "bog" polygons, rasterisation rule, and 4- vs 8-neighbour dilation. Was any analogous mask applied around Norwegian polygons (asymmetry with "same logic" design principle)?
7. **l. 486-487 – AR50 fraction** {changes results}: AR50 version; rasterisation rule at 50 m; denominator when part of a 250 m cell lacks AR50 values; is "without AR50 value" all 25 sub-cells missing or any?
8. **l. 496 – WorldCover screen** {changes results}: Which class codes count as "water" (80 only, or 90/70?) and "unmapped" (0/no-data, sea outside tiles?); how 10 m geographic pixels were allocated to 250 m EPSG:3035 cells.
9. **l. 489-491 – EPM resampling** {changes results}: EPM native format/resolution; majority tie-breaking; treatment of NA sub-cells.
10. **l. 470, 875 – domain construction** {changes results}: Sources of region IV boundary and EU-27 boundaries; definition of "extent of our climate data"; how the 5 km working-grid domain maps onto 250 m cells.
11. **l. 450-454 – survey footprint** {changes results}: Which orthophoto projects and their geometry source; how the Hedmark 2012 survey (no strip table) was handled; were Norwegian presences outside the footprint kept?
12. **l. 443-447 – type A definition** {changes results}: Does "A" include A6 (ridge raised bog/kanthøgmyr) and any other sub-codes? Rule for "adjoining" in the dissolve (tolerance)?
13. **l. 603-606 – DI computation** {changes results}: Importance type (permutation VIMP? for which class?), handling of negative importances, how "mean distance between training cells" was computed with a large n (all pairs vs. subsample), and in CV which training set is used for the nearest neighbour and the normaliser; whether the Tukey fence is over the pooled 20 pairs.
14. **l. 596-597 – skill-curve binning** {changes results}: Are bin edges quantiles of held-out bog offsets pooled over all 20 pairs (each bog counted up to four times)? Are the outer bins open? Which metrics per bin? What CI percentiles? "Skill curves are fitted" — is there a smoother or are binned values reported?
15. **l. 582-583 – pairwise arm fits** {changes results}: Five forests (one per training partition) scoring four test partitions each, or 20 separate fits? Trees and balancing per fit?
16. **l. 618-622 – strict criterion** {changes results}: Is the 10th percentile over cells or polygons; is the strict test applied to cell scores or polygon-mean scores; future scores come from the production forest but the reference from a second forest's OOB — is that the intended comparison? Number of trees in the second forest, seed, quantile type, and range of cuts in S8?
17. **l. 613-614 – polygon class** {changes results}: Is a polygon's predicted class the argmax of mean probabilities or the majority of its cells' classes? How are polygons without a cell centre handled?
18. **l. 549-551 – window rule** {changes results}: Is the slice at exactly t0 included? What does the window contain at t0 = 0 (and for EPOCH-2 at t0 < 1 ka)? Are hull-boundary points "inside"? Are shares over pixels or weighted by bog cells?
19. **l. 909-910 – deglaciation** {changes results}: How the deglaciation age is derived from the ice-free-land layer (first ice-free slice, or continuously ice-free thereafter; sea-level treatment); is the same date applied to EPOCH-2? What is the "present-day slice" for the no-date pixels in each record?
20. **l. 545, 906 – Berkeley Earth offsets** {changes results}: Which product; how values reach 30" pixels (nearest 1° cell vs bilinear); does the offset apply only to bio10 (no precipitation correction)?
21. **l. 881-882 – no-data handling** {changes results}: Exact list of variables zero-filled; before or after resampling; the gsp no-data code; behaviour of bilinear interpolation at coastal NA neighbours.
22. **l. 512, 883 – terrain** {changes results}: Aggregation function, elevatr zoom, slope algorithm and unit; bilinear extraction or cell read for European terrain.
23. **l. 631 – persistence spatial blocks** {changes results}: Cut distances PS_KM; CV scheme over blocks; balancing of the 500-tree forest; single-predictor AUC direction; "change" as difference for all variables?
24. **l. 578 – partitions** {minor}: Handling of n_bog not divisible by 5 and ties at cuts; cut closure.
25. **l. 529-532 – occupancy grid** {changes interpretation}: Prevalence is read from a frame with prevalence fixed by the 25:1:1 design per block and stratified draw — is it reported raw? Bin closure; reference population and SD definition for the gsp shift.
26. **l. 528 – Q1 comparison** {changes interpretation}: What exactly is compared (quantiles, share beyond training bogs/all cells)?
27. **l. 625 – reliability interpolation** {changes interpretation}: Interpolation method and bin anchor points; behaviour below the first bin; reference median from both blocks' bogs?
28. **l. 917-919 – sensitivities** {changes interpretation}: KDE kernel, bandwidth, scaling; which t0 the sensitivities use; how bio06 is measured; whether the reference hull uses 250 m or 30" values.
29. **l. 611 – projection mask** {changes interpretation}: Land-cell definition for mainland Norway; is the land-use screen applied to projected cells; are training-cell predictions in the maps in-bag?
30. **l. 586-587 – fold summaries** {minor}: How fold metrics are aggregated (mean/median/pooled); G-mean definition; AUC implementation.
31. **l. 511, 516 – GCM** {changes interpretation}: Reason for and implication of a single GCM (GFDL-ESM4).
32. **l. 894-897 – TraCE ratios for bio18/bio06** {minor}: Anomaly form for bio18 (ratio?) and bio06 (difference?).
33. **l. 635 – software** {minor}: R and package versions (sessionInfo), and all random seeds used anywhere in the pipeline.

Files opened: methods.md
