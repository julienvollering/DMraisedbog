# Decision table: "Labels, land-use screen and absence draw" (pilot)

> **Superseded for the text it covered (2026-12-17):** the section was dissolved into "Training data: three classes in two blocks"; see `ms/shorten/ledger_trainingblock.md` (plan 4a). Decisions here stand unless that table changes them.

Status (2026-12-11): **closed.** 570 -> 355 words (budget 250). Decided, applied, both reading
tests done, JV's edits committed (1c85b40) and two small fixes after them.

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

## Where the text is

Only in `ms/ms.qmd` (section and S1 Text); this file holds decisions, not text. To see what
the decisions did: `git diff 2eeb3a0 5494968 -- ms/ms.qmd`.

**Departures from the table when applying it:** D1 and D4 were corrected, not only shortened.
The old rationale ("a random draw would fill the training set with cold uplands"; "warm strata
sampled at far higher rates than cool ones") is false: both blocks' candidate pools peak at
15-16 °C, so a random draw crowds the middle and thins both ends. The same correction was made
to Discussion note (vii).

## Cold-read questions for JV (step 4)

1. Why is a cell that is one-third peatland not in the training data?

> Because mixed cells were excluded (using either AR50 or EPM)

2. Why was the land-use screen applied to the European block too, not only to Norway?

Both blocks have absences of raised bogs that we know not to be attributable to climate (e.g. lost raised bogs in urban areas or under cropland).

3. What does drawing the same number of absences from every 1 °C stratum do to the warm end
   of the training data, and which later analysis has to undo it?

> It maintains the same raised bog prevalance in each stratum (which does not reflect true prevalences across the study area), and the occupancy analysis has to undo it by design-weighting the results.

**Outcome (2026-12-11):**
1. Pass on *what*, but the text gave no *why*. Fixed: "mixed cells, which fit neither class,
   were excluded".
2. JV gave a different reason from the text: both blocks hold absences that are not climatic
   (bogs lost under towns or cropland), not the text's symmetry argument. **Open, for JV:**
   replace the third screen sentence with "Both blocks contain such land, so both were
   screened" (saves about 15 words)? **JV: yes; applied.**
3. **Fail, caused by the text.** "Same raised-bog prevalence in each stratum" is the 25:1-per-
   stratum misreading the reader agent also made. Fixed: the total is stated first, then split
   equally among strata "however many raised bogs a stratum held", and the consequence for
   prevalence is spelled out, with a pointer to the model-free reading.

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

## Calibration from the pilot (2026-12-11)

Cutting reached 275 words; making it readable to the outside reader and to JV brought it back
to 365. The *how* moved to the Supplement easily; what cost words was spelling out *why* and
*what follows*, which both readers needed. Implications for the other sections:
- Budgets assumed cutting alone; a section that has to explain its reasoning needs more.
  Expect about 1.3-1.5 x budget after the reading tests, or cut harder elsewhere.
- Some of the explanation here can be paid for by a later section: the model-free subsection
  repeats why the draw distorts prevalence, and can now just refer back.
- Run the outside reader *before* JV's cold read, and rerun it after its fixes: the first round
  of fixes did not remove the misreading that JV then made (question 3).
