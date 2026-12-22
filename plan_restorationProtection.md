# Plan: restoration and protection of the raised bogs, against their projected fate

Status 2026-12-21 (later): **ported.** `R/pl0_collateRestorationProtection.R` and
`R/pl2_restorationProtection.R` are in `R/RUNALL.R`; `ms/make_figures.R` writes the `rp_*`
study numbers and `tbl_restoration_protection` (S10 Table); Results paragraph, Methods
subsection and acknowledgement in `ms/ms.qmd`. Every number in section 2 reproduces, except
candidate bogs unprotected: 12 of 16, not 11 (the exploration's "beside" included the
dropped AR50 complex rule). Earlier status: exploration done. Exploratory scripts:
`R/archive/explore_restoration_collate.R`, `R/archive/explore_restorationOverlay.R`,
`R/archive/explore_bogProtection.R`; outputs in `output/explore_restoration/`; findings in
`notebook.md` (2026-12-21 (b) and (d)).

## 1. Question and scope

Short form in the manuscript (a paragraph in the Results of the scenario section and one
Supporting-information table, no new main figure). Two questions on the 564 Lyngstad
raised-bog polygons, read against their fate in the scenario figure (polygon-mean
probabilities, argmax; `output/pl2/scenario_comparison_polygons.csv`):

1. **Restoration.** Which raised bogs have mire-restoration projects in them (completed,
   planned, candidate), and what does each scenario predict for them?
2. **Protection.** Are the raised bogs that persist under SSP1-2.6 less protected than those
   lost under both scenarios?

Raised bogs are not central to the restoration programme (2.1% of the mapped restoration
actions are inside a raised-bog polygon), so the text frames this as "where restoration
and protection meet the raised bogs", not as an evaluation of the programme.

## 2. Headline numbers from the exploration (to be reproduced by the pipeline)

Restoration (register snapshot 2026-12-21):
- 24 distinct raised-bog polygons have completed or planned restoration work inside them:
  7 stay raised bog under SSP1-2.6 only, 17 are lost under both scenarios; none is
  raised bog under SSP3-7.0.
- All 17 candidate projects (not yet assessed: `SkalBefares`, `Uavklart`) in or beside a
  raised bog are on bogs lost under both scenarios (12 in, 5 within 250 m; 16 distinct
  bogs).
- Projects off raised bogs really are off them: a project point is a median of 17 m from
  its own mapped actions (98% within 250 m). Eleven projects have the point outside and the
  actions inside a bog; they count as in.

Protection (Miljødirektoratet naturvernområder, snapshot 2026-12-21; bog protected if
>= 50% of its area is inside a protected area):
- No: the persisting bogs are, if anything, more protected. 16 of 108 (15%) of the
  polygons that persist under SSP1-2.6 are protected, against 43 of 433 (10%) lost under
  both. Fisher odds ratio 1.6 (0.8-3.0), p = 0.17. Within survey regions (Mantel-Haenszel)
  it is 2.3 (1.1-4.7), p = 0.02. Logistic with log(area) and region: persists +0.92
  (SE 0.34). The same order under any-overlap (17% vs 11%) and area-weighted (21% vs 14%)
  measures; median size is the same (6 ha).
- The policy-relevant figure: **85% of the persisting bogs (92 of 108) are unprotected.**
  All of those in Namdalen/Fosen (21) and Nordland (2) are unprotected: none of the 41
  Namdalen/Fosen bogs lies in a protected area (median 2.9 km to the nearest one).
- Every protected raised bog is in a nature reserve (naturreservat); no national park,
  landscape protection area or other form covers one. Proposed protected areas cover 2
  bogs.
- Restored bogs: of the 23 distinct bogs with completed work inside, 16 are in nature
  reserves. Candidate bogs are mostly unprotected (11 of 16).

## 3. Pipeline design

Two scripts, listed in `R/RUNALL.R`:

**`R/pl0_collateRestorationProtection.R`** (shared upstream; needs network). Downloads and
collates both registers into `data/`, pinned to a snapshot date in `R/config.R`
(`RESTORATION_SNAPSHOT <- "20261221"`). If the snapshot folder exists, it skips the
download, so a rerun reproduces the same data; a new date fetches a new snapshot.
- Statsforvalteren, public view layers: `Myrrestaurering_punkt_visningslag_offentlig`
  layers 4 (projects) and 10 (dams), and `Myrrestaurering_linje_og_flate_visning` 13
  (ditches), 14 (reprofiling), 15 (breach dams), 19 (peat cuttings). Layers 8 and 9 are
  dropped (unused).
- Miljødirektoratet `vern/MapServer` layers 0 (naturvern_omrade) and 4 (foreslatt).
- Writes `data/Statsforvalteren/myrrestaurering_<date>.gpkg` and
  `data/Miljodirektoratet/naturvern_<date>.gpkg`. Text-typed attributes; empty geometries
  dropped and counted.

**`R/pl2_restorationProtection.R`** (after `pl2_compareScenarios.R`). Reads the two
GeoPackages, `lyngstad-MTYPE_A` and `scenario_comparison_polygons.csv`; no rasters
needed. Steps:
1. Link each action to its nearest project point within 3 km. Print the name-agreement and
   point-to-action-distance checks.
2. Per project: in raised bog (point or any action inside an M_TYPE A polygon), within
   250 m, or elsewhere.
3. Per bog polygon: protected share, protection type, proposed share, and region.
4. Write **one per-bog table**, `output/pl2/bog_restoration_protection.csv` (ID, fate,
   protected, prot_type, n projects in / beside by status group), and one summary,
   `output/pl2/restoration_protection_summary.csv`. Run the Fisher and Mantel-Haenszel
   tests in the script and write them to the summary.

`ms/make_figures.R` reads the per-bog table for the numbers and the S-table. Optional:
mark protected bogs in Fig 6B (filled vs open symbols), if JV wants it in a figure.

**Dropped from the exploration, deliberately:**
- The AR50 "same mire complex" rule. It is weak (AR50 maps forested mire as forest, and
  the complexes fragment), it is slow (2 min of AR50 reading), and it adds only four
  completed projects (Aursundlia 1, 2, 4, 5), 0.4-1.3 km from the nearest raised bog.
- The 250 m-class reading at restoration sites. The headline is polygon-level, like
  Fig 6B; the 250 m reading would mostly restate the over-prediction elsewhere.
- The zoom figures. They were a check, now recorded in the notebook.

## 4. Decisions for JV

1. **Designations.** The default counts all current naturvernområder (any verneform) and
   reports proposed areas separately. On current data this equals "nature reserves",
   because no other form covers a raised bog. Include anything outside the vern register
   (e.g. Natura-type registrations, kommune plan zones)? The exploration did not.

> JV: No, only the register, as is.

2. **Protected threshold.** >= 50% of the bog's area. The result is insensitive to it
   (protection is nearly all or nothing: 49 of the 70 overlapping bogs are > 90% inside).

> JV: 50% is fine.

3. **Headline count for restoration.** "In" (24 bogs) or "in or within 250 m" (28 bogs)?
   The plan reports "in" as the headline and gives the 250 m count in the S-table.

> JV: Strictly "in" since the Lyngstad polygons are quite accurate.

4. **Data citation.** Statsforvalteren (permission obtained; the licence wording is still
   to be supplied by JV). Miljødirektoratet, Naturbase, NLOD 2.0.

> JV: No specified license for the Statsforvalteren data, but the permission is sufficient and should be acknowledged in the manuscript.

## 5. Caveats to carry into the text

- The protection comparison is descriptive: persistence is set by summer warmth (notebook
  2026-11-19), and protection history differs by county; the within-region test controls
  only for survey region.
- The register is a live database: counts change with the snapshot date. The register's
  restored-area field is undocumented and not used.
