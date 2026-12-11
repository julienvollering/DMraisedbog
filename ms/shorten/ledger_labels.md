# Decision table: "Labels, land-use screen and absence draw" (pilot)

Status (2026-12-11): **JV decided; applied to `ms/ms.qmd` (570 -> 320 words; budget 250).
Outside reader done (below); JV cold read pending.**

Placement: **B** body, **S** Supplement (S1 Text unless noted), **C** code only, **X** cut
(redundant with another section). Claims are those in `claims.md`.

**JV:** write `ok` or your own placement (and a note) in the JV column.

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| N1 | Norway labels from AR50 peatland class (60, myr), rasterised at 50 m, aggregated to a peat fraction per 250 m cell | C2 | B (source and idea); S (class code, 50 m route) | The reader needs to know where "other peatland" comes from; the raster route is *how* | absence | ok |
| N2 | Fraction >= 0.5 other peatland, < 0.1 non-peat, in between and no AR50 value excluded | C2 | B ("mixed cells excluded"); S (thresholds) | That mixed cells are left out matters for trust; the cut values are for reproduction | | ok |
| E1 | Europe labels from European Peatland Map 2025, a compilation of national maps, majority resampling to 250 m | C2 | B (source); S (majority resampling) | As N1 | | ok |
| E2 | Category 0 -> non-peat, 1 -> other peatland, 2 (soil mosaic) excluded "exactly as Norway's mixed cells" | C2 | B, one clause, no category numbers | The parallel with Norway is design decision 3 | | ok |
| E3 | Cells outside the mapped countries excluded as unknown | - | X | Already true by construction: the European domain is intersected with the map's country coverage (Europe section) | | ok |
| E4 | Map composition on the buffered grid (x% non-peat, y% peat-dominated, z% mosaic) | - | S | Descriptive of the source, supports no claim | | X, purely descriptive of an external product |
| E5 | Generous raised-bog mask before the draw (components, one-cell dilation, Austria gap, mask share), purpose: unqualified bogs unlabelled rather than false absences | C1, C3 | B (purpose, one sentence); S (components, share) | Purpose is what a reviewer asks; the recipe is *how* | absence | ok |
| L1 | Why screen: cropland, built-up and water carry no information about peat climate; would charge drainage, cultivation and the sea to warming | C1, C2 | B | The *why* of a choice | | ok |
| L2 | Rule: ESA WorldCover 2021, 10 m; dropped if > 50% cropland + built-up or > 50% water + unmapped | C1 | B ("more than half"); S ("+ unmapped", 10 m) | Short enough to keep in plain words | | ok |
| L3 | Screen removed 2% of Norwegian (21 of 1,137) and x% of European raised-bog cells | - | S | A result, not a method; no claim depends on it | | ok, but could be raised as a concern by reviewers so could also be B |
| L4 | Removed more absence candidates (water in Norway, human land cover in Europe); why both blocks: one-block screen "would have manufactured a warm-flank asymmetry" | C3 | B (why both blocks, plain words); S (where it removed what) | Design decision 3; "warm-flank asymmetry" is not plain | | ok |
| D1 | Why stratify: absences far more numerous, non-peat pool dominated by climates far from bogs; random draw fills the set with cold uplands, leaves warm edge thin | C1, C5 | B, compressed | The *why* | | ok, but explain why random would prefer cold uplands over warm lowlands |
| D2 | 25 absences per raised-bog cell per absence class per block; same number per 1 °C stratum of bio10 | C3, C5 | B | Needed to read the design weights (C3) and the frame table | bio10, stratum | ok |
| D3 | Cap by available candidates; shortfall redistributed equally over other strata | - | S | *How* | | ok |
| D4 | Equal allocation samples warm strata at far higher rates; Europe contributes cells beyond the Norwegian envelope without a separate rule | C3, C5 | B | Explains why the occupancy reading must be design-weighted, and Discussion (vii) | | ok |
| D5 | Within a stratum, random without replacement | - | S | *How*; standard | | C |
| D6 | "The pooled training frame held N cells (@tbl-frame)" | - | X | Results, Training data gives the frame and the table | | ok |

**Terms not on the allowed list:** *absence* / *presence* (standard SDM words; propose adding
them to the list), *stratum* (propose: keep, defined in D2 as "1 °C band of bio10"; the
occupancy grid already calls its 2 °C classes "bands", so "stratum" keeps the two apart).
**bio10** is defined in "Study system" item 4; if the schematic replaces that list, it is
defined here instead (done in the draft below).

## Proposed body text (draft, about 250 words)

*Norway.* Absence candidates were labelled from the peatland class of the AR50 land-resource map [TODO cite: NIBIO AR50]: cells mostly covered by peatland were *other peatland*, cells with almost none were *non-peat*, and mixed cells were excluded (thresholds in S1 Text).

*Europe.* The European Peatland Map 2025 [@tannebergerPeatlandMapEurope2017; @Tegetmeyer2025], a compilation of national maps, was used in the same way, its soil-mosaic category counting as mixed.
A deliberately generous mask first removed every cell that could be a raised bog (S1 Text), so that a raised bog that did not qualify as a presence became unlabelled rather than a false absence.

*One land-use and water screen.* Cropland, built-up land and open water say nothing about whether the climate supports peat; counted as non-peat, they would charge drainage, cultivation and the sea to warming.
Every candidate cell of both blocks was dropped if more than half of it was cropland and built-up land, or water, in the ESA WorldCover map for 2021 [@zanagaESAWorldCover102022].
The screen removes mostly water in Norway and farmland in Europe, so screening one block alone would make their absences differ for reasons unrelated to climate.

*A climate-stratified absence draw.* Drawn at random, absences would come mostly from cold uplands and leave the warm edge thin.
We drew 25 absences per raised-bog cell for each absence class and block, the same number from every 1 °C stratum of bio10 (mean temperature of the warmest quarter) as far as candidates allowed (S1 Text).
Warm strata, with few candidates, are thus sampled at far higher rates than cool ones, and the European block supplies labelled cells well beyond Norway's climate.

## Moved verbatim to S1 Text (to be edited later)

*Labels.* Norway: absence candidates were labelled from the peatland class (class 60, myr) of the AR50 land-resource map, rasterised at 50 m and aggregated to the fraction of each 250 m cell mapped as peatland.
Cells with a peatland fraction of at least 0.5 were *other peatland*; cells with a fraction below 0.1 were *non-peat*; cells in between and cells without an AR50 value were excluded rather than assigned to either class.
Europe: the European Peatland Map 2025 was resampled by majority to the 250 m grid.
Map category 0 (no peatland) became *non-peat* and category 1 (peat-dominated) became *other peatland*; category 2 (peat in a soil mosaic) was excluded.
On the 250 m grid of the domain plus a 5 km buffer, the map was `r pc(epm_share("non-peat"), 0)` non-peat, `r pc(epm_share("other-peat"), 0)` peat-dominated and `r pc(epm_share("excluded (soil mosaic)"), 0)` soil mosaic.

*Raised-bog mask (Europe).* The mask removed from the European candidate pool all Natura 2000 raised-bog and blanket-bog sites of any quality, raised-bog and blanket-bog vegetation plots, and the bog peatland polygons of the European Peatland Map, which are available for every domain country except Austria, all dilated by one cell (`r pc(msk[["mask share of domain"]], 0)` of the buffered grid).

*Land-use and water screen.* A cell was dropped if more than 50% of its area in the 10 m ESA WorldCover map was cropland plus built-up land, or more than 50% was water plus unmapped.
The screen removed 2% of Norwegian (21 of 1,137) and `r pc(1 - fr("raised bog", "Europe") / S("n_eu_presence_cells"), 0)` of European raised-bog cells (`r n0(S("n_eu_presence_cells") - fr("raised bog", "Europe"))` of `r n0(S("n_eu_presence_cells"))`).
It removed more absence candidates, mostly water in Norway and human land cover in Europe.

*Absence draw.* A stratum with fewer candidates than its share gave all it had, and the shortfall was redistributed equally over the other strata.
Within a stratum the cells were drawn at random without replacement.

Cut (redundant): "Cells outside the mapped countries were excluded as unknown" (the domain is
already restricted to the map's countries); "The pooled training frame held N cells" (in
Results, Training data).

## Cold-read questions for JV (step 4)

1. Why is a cell that is one-third peatland not in the training data?
2. Why was the land-use screen applied to the European block too, not only to Norway?
3. What does drawing the same number of absences from every 1 °C stratum do to the warm end
   of the training data, and which later analysis has to undo it?

## Outside reader (2026-12-11)

A reader agent (ecologist persona, no code access) read the rendered Methods up to this section.
It got all four paragraphs right and answered question b; a and c only partly (it inferred
the mixed-cell exclusion, and missed what the warm-end oversampling does to the model).
**Fixed** (275 -> 320 words): the screen rule ("and ... or" read ambiguously); "25 per
raised-bog cell" against "the same number per stratum" (read as contradictory; now a total
spread over strata, shortfall moved); the 23% now names its set (European non-peat); the mask
now says what it covers, names the large sites without plot records, and why Norway needs none;
"unlabelled" vs "excluded" unified; the soil-mosaic category is "likewise excluded".
**Not fixed, for JV:** (1) *why* mixed cells are dropped is not said; (2) a reviewer would ask
whether oversampling warm absences pushes the forest's raised-bog score down at the warm end
(Discussion vii; Methods could point there in one clause); (3) AR50 is undefined beyond
"land-resource map" (TODO cite); (4) stratum edges and range are not given (S2 Table? S1 Text).
**Length:** the fixes cost 45 words. Candidates to win them back: drop "Norway needs no such
mask, because its survey is complete" (12) or the 3% / 23% example (about 20).
