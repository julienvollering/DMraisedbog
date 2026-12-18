# Decision table: "Training data: three classes in two blocks" (restructure, plan 4a)

Status (2026-12-18): **closed (JV), 1,125 -> 959.** The final outside read's points (end of file) were not taken up. Replaces, for the text they covered: the pilot
(`ledger_labels.md`, "Labels, land-use screen and absence draw"), M5 (`ledger_europe.md`),
M8 (Norway) and M13 (Why three classes). Their decisions stand unless a row here changes
them. After the verbatim move (ab99c15) and the join-up pass (8137b82) the block is 1,132
words: Three classes 196, Norway 327, Europe 409, shared 200. The old subsection budgets add
up to 750 (guides only; Methods is 4,292 against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. The block serves **C1** (pooled data reach
the climates Norway is moving into), **C2** (the third class says what a lost bog becomes)
and **C3** (the model-free reading in Europe needs the draw and its weights).

What the rest of the paper already carries:
- Study system (M14, not yet cut): design decisions 1-3 (pool, three classes, same
  construction in both blocks).
- Fig 1 caption: the 563 mapped polygons kept after the screen, the European presence
  cells before and after the screen, the survey footprint, the domain's layers.
- Results "Training data": the training-cell counts per class and block, and their bio10
  ranges.
- S1 Text: thresholds of the AR50 labels, the European map's categories, the mask's
  contents, the screen's losses, the draw's shortfall rule, the discarded large sites.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Three classes (196)

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| T1 | A raised bog is a climatic intermediate; colder/wetter other mires, warmer/drier mineral soils; a binary model lumps the two flanks and cannot say which way a bog moves | C2 | B | The *why* of three classes | | ok, add citation of @parviainenClimateEnvelopesMire2007 and @vanderveldeEmergingForestPeatland2021 |
| T2 | Every training cell labelled on a 250 m grid (EPSG:3035) as raised bog, other peatland or non-peat | C2 | B | Moved here from the Norway block: it applies to both | | ok |
| T3 | *New:* a cell of either other class is an *absence* of raised bog | - | B | Defines the term once, before the blocks use it (plan 4a) | absence | ok |
| T4 | The probability of raised bog is the quantity of interest; the split of the rest says what a site becomes | C2 | B | What the third class buys | | ok. Do we need to defend the decision to include other peatlands, since we are projecting into warmer, not colder? |
| T5 | Same labels on both blocks by the same logic; *new:* each block has a source of raised-bog cells, an area where absences can be trusted, and a peatland map; screen and draw shared | - | B, shortened to the three parts | Signposts the next two subsections; the headings and the parallel order say the rest | | ok |

## Norway block (327)

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| N1 | Systematic inventory by stereo interpretation of aerial photographs, NTNU University Museum, 2012-2023, five reports cited | C1 | B | The source | | ok |
| N2 | Every mire massif assessed; concentric, eccentric or plateau raised bog (type "A" in the survey database) delineated | C1 | B; X "in the survey database" | What counts as a typical raised bog in Norway; the two TODO(JV) comments stay | | ok |
| N3 | Adjoining polygons dissolved into N contiguous polygons of N km^2^ (Fig 1) | C1, C7 | B the dissolve (Results count polygons); X the two numbers | The Fig 1 caption gives the 563 polygons the Results use; a second, larger count here invites a reader to reconcile them | | X. I dont see how the dissolve is material when we rasterize anyways |
| N4 | The survey was complete within its areas, so the absence of a mapped raised bog is informative there and nowhere else | C1 | B | The reason Norway's absences are trusted, and the contrast with Europe | | ok |
| N5 | Footprint reconstructed from the project coverages in the reports (N projects, 2008-2015), the area given in Lyngstad 2016, and stripes present in the data but not in the reports | - | S (S1 Text, new *Survey footprint* paragraph) | *How*, for reproduction; the TODO(JV) on the project count moves with it | | ok |
| N6 | Footprint covers N km^2^ of southern, eastern and central Norway; all Norwegian absences drawn inside it (Fig 1B) | C1 | B; X the area | Where; Fig 1B shows the extent | | ok, but maybe focus on that it covers most of the typical raised bog region and very few raised bogs in Norway are likely to be missed |
| N7 | Presence: centre inside a polygon. Absence candidate: centre in the footprint, not touching a polygon nor its neighbour cell, so a partly covered cell is never an absence | C1 | B | The cell rule | absence | ok |
| N8 | Absence candidates labelled from AR50's peatland class: mostly peatland -> other peatland, none or almost none -> non-peat, mixed excluded (thresholds in S1 Text) | C2 | B | The peatland map of the block | | ok |

## Europe block (409)

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| E1 | The block supplies all three classes and contains Norway's whole projected bio10 range | C1 | B | Purpose (M5 E11) | bio10 | ok |
| E2 | Natura 2000, 7110 and 7120, within region IV (Fig 1A) | C1, C3 | B | Source (M5 E1) | | ok |
| E3 | Region IV is where typical raised bogs are characteristic; the codes alone may not separate them from other ombrotrophic peatlands (S2 Fig); the price is a small area above 18 °C (Results) | C3 | B; *option:* name Atlantic raised bogs and cite @joostenMiresPeatlandsEurope2017 (p. 4) instead of "other ombrotrophic peatlands"; X the price clause | The price is stated in Results ("because we confined it to the typical raised bog region"); reasons once, in Methods, but the consequence is a finding | | ok and yes to naming Atlatic raised bogs with citation |
| E4 | A site delimits a protected area, not a habitat, so the bog is located by a rule by site size; small sites rasterised (some cells not bog); large sites by vegetation-plot cells | C3 | B | Unchanged from M5 | | ok |
| E5 | Deliberately narrow: no presence where the bog cannot be located; leaves out 381 of 483 sites, costing statistical power (S1 Text) | C3 | B | Unchanged from M5 | | ok |
| E6 | Absences from region IV within the EU-27, because Natura 2000 exists only in member states | C3 | B | The European counterpart of N4 | absence | ok |
| E7 | Domain also limited to the climate-data extent and to the countries covered by the European Peatland Map | - | X the limits; B the map as the labeller (E8) | **Checked 2026-12-17:** neither limit removes any area (region IV x EU-27 is 495,223 km^2^ with or without them; the map covers every EU-27 state but Cyprus and Malta). Answers M5's open point. The Fig 1 caption lists both layers: drop them there too? | | ok, drop from Fig 1 caption, yes. |
| E8 | European Peatland Map 2025 (a compilation of national maps) labels the absence candidates as AR50 does in Norway, its mixed category excluded | C2 | B | The peatland map of the block | | ok |
| E9 | A generous mask excludes cells near any Natura bog site, bog plot or mapped bog polygon (S1 Text), so unused raised bogs do not become false absences; Norway needs none, its survey being complete | C3 | B | The European counterpart of N4; keeps the contrast | | ok |

## Land-use screen and climate-stratified draw (200)

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| S1 | Cropland, built-up land and water say nothing about climate; as non-peat they could misattribute absence to climate | C1 | B | Why the screen | | ok |
| S2 | Drop a candidate cell if > 50% cropland + built-up or > 50% water (WorldCover 2021) | C1 | B | The rule | | ok |
| S3 | A random draw crowds absences into common climates (N% of European non-peat candidates above 18 °C) | C3 | B | Why stratify | | ok |
| S4 | Absences of each class per block = 25 x the block's raised-bog cells, split equally over 1 °C bio10 strata; shortfall passed on (S1 Text) | C3, C5 | B | The draw | bio10 | ok |
| S5 | Rare climates sampled at higher rates (N% above 18 °C); the share of bogs in a stratum is not their prevalence; the model-free analysis weights this back | C3 | B | Needed by the model-free section | | ok |

**Terms:** *absence* is now defined (T3). No other term outside the allowed list.

**Expected length:** about 1,030 after the cut (N3, N5, N6 numbers and N5 to S: about 65;
E3 price clause and E7: about 45; T5 shortened: about 20), before the reading tests. The
old budgets (750) are not reachable without cutting reasons the reading tests asked for;
the Methods total is the binding number.

**Supplement moves:** S1 Text gets a *Survey footprint* paragraph (N5, with its TODO).

**Carried over from M5 (open, not proposed for the body):** why 1 km^2^; bias from the
plot requirement (uneven European Vegetation Archive coverage); plot location precision;
whether 7110 catches Atlantic raised bogs (the Joosten citation, `ledger_europe.md`, and
the TODO(JV) in the Norway block on Atlantic raised bogs in Norway's region V).

## Cold-read questions for JV (optional)

1. What is an absence here, and why are Norwegian absences trusted only inside the survey
   footprint?
2. Why does Europe need a mask that Norway does not?
3. Why are absences drawn equally across temperature strata, and what does that do to the
   share of raised bogs among the training cells?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

## Rewrite (b4207ac)

1,132 -> 1,020. Applied as decided. T1: both citations after the flank sentence. T4 (JV's
question): one sentence added on why other peatland is a possible outcome. E3: the option
taken (Atlantic raised bogs, Joosten p. 4), price clause cut. E7: limits cut from the body;
the Fig 1 caption still lists them (JV's call, not asked again). N5 and its TODO to a new
S1 Text paragraph, *Survey footprint (Norway)*.

## Outside reader (step 5)

**Round 1** (1,020 words; (a) sure, (b), (c), (d) fairly sure; (d) "unconvinced"). Fixed:
- "absence" in two senses (a labelled class and an unlabelled candidate): candidates are
  now "given one of the two absence classes"; the draw names "other-peatland cells, and
  non-peat cells" instead of "absences of each class".
- T4's sentence read as contradicting the flank argument (other mires are on the cold
  side, so how can warming make a bog one?) and "become" as a succession claim: now "which
  of them a site's climate comes to resemble", and the flank is "not set by warming alone,
  because precipitation changes too". **Changes a sentence of the closed pilot; JV to check.**
- "the raised-bog band" undefined; "labels them"; "them" for typical raised bogs.
- Why the footprint is "reconstructed": now "reconstructed from the photo projects listed in
  the survey reports".
- 381 of 483 sites: the number that remain is now given (inline).
- The European map's labelling now names its categories (the reader asked whether AR50's
  thresholds applied).
- The mask: "near" is now "within one cell"; "mapped bog polygon" now names the map; "first"
  is now "before labelling".
- 18 °C anchored ("a summer warmth Norway does not reach today").
1,020 -> 1,087.

**Open, not taken up** (reviewer-level, for JV):
- Region IV truncates the cold, wet flank (blanket and aapa mires) that motivates the
  three classes; in Europe that flank is only what region IV holds, and Norway supplies the
  rest.
- Label comparability between blocks (AR50 vs a compilation of national maps; a complete
  inventory vs Natura plus plots; a mask in one block): could the model learn block
  differences that line up with climate? (`dataset` never enters the model, but the
  sources differ.)
- The land-use screen removes drained, cultivated former bogs of the warm lowlands; and
  WorldCover 2021 against 1981-2010 climate.
- Raised bogs outside Natura 2000 that the European Peatland Map does not flag as bog can
  still enter as other peatland.
- Direction of the draw's distortion of prevalence (left to the model-free section).
- Presence quality (7120, small-site rule, plot precision; carried over from M5).

**Round 2** (1,087 words; (a), (b) sure, (c), (d) fairly sure). Fixed: "an area in which
absences can be trusted" and "sorts the absences" made "absence" sound like a third thing
(now "a cell without a recorded raised bog is a true absence", and the map "decides whether
such a cell is other peatland or non-peat"); the forward reference to the screen and draw
("described last"); the flank sentence read as a muddled repeat (now "This matters even
under warming, because precipitation changes too: a site's climate could come to resemble
either flank"); type "A" is the survey's own code; the mask's "bog polygon" was a category
the map was not said to have (now "peatland polygon that the European Peatland Map types as
bog") and "within one cell" did not say the site itself goes too; "Norway needs no such
mask" against Norway's own one-cell margin (now "no mask beyond the one-cell margin around
its mapped bogs"). 1,087 -> 1,103.

**Open, not taken up** (adds to round 1's list):
- "The European block supplies all three classes" (JV's wording): Norway does too; the
  reader asked why it is said of Europe.
- 4 or 8 neighbours in "bordered a cell that did"; how exact the reconstructed footprint is.
- The strata's range (each block's own or pooled) and how the shortfall is passed on (S1
  Text has the second).
- With flat absences, the share of bogs per stratum is the bogs' own histogram: one clause
  would make the direction of the distortion plain.
- Why 25 per bog, why stratify on bio10 only, and how the draw interacts with the balanced
  forest (probabilities vs ranking).
- The exclusions (mixed cells, cropland) may make the classes look more separable than they
  are; spatial autocorrelation within sites; presence-cell counts per block (Results and
  Table 1 give them).

**Render:** clean apart from the PLOS template's "Only two paragraph" messages (16: one
more than before, for the new *Survey footprint* paragraph of S1 Text).

## JV's salvaged marks (applied after round 2)

JV's marks on N3, N6, E3 and E7 were not saved when the table was first read; salvaged and
applied after the two outside-reader rounds. E3 was already as JV wanted. N3: the dissolve
sentence cut (Fig 1 reference moved to the delineation sentence). Not changed, reported to
JV: *Projection and reliability mapping* still counts "563 of the 564" polygons, and those
are the dissolved polygons (the Results' unit: polygon means, the transitions table), so
the dissolve is material there even though presences are rasterised. N6: the footprint
"covers most of the Norwegian part of the typical raised bog region ..., so few Norwegian
raised bogs are likely to be missing from the inventory" (JV's claim, not checked here).
E7: the Fig 1 caption now reads "the typical raised bog region (region IV) within the
EU-27". Norway block 266 -> 283; block 1,120. Render clean (16 template messages). Not run
past the outside reader again.
N3 revisited (JV, 2026-12-17): the dissolve mentioned briefly after all, as the unit in
which change at the mapped bogs is reported.

## JV's edits and final outside read (2026-12-18)

JV's edits committed (a4d623c, 161238f): 1,103 -> 967. Render: `[@joostenMiresPeatlandsEurope2017; @s2-fig]`
gives "Citeproc: citation s2-fig not found" (a cross-reference inside citation brackets).
Final outside read (sure on six paragraphs, fairly sure on two, unsure on the draw), reported to JV, not fixed:
1. The draw sentence ("a large pool of other-peatland cells and the non-peat cells ... and stratified
   the sample") reads as a pool drawn first and then stratified; the reader could not tell that 25 per
   raised-bog cell per class is the final count (as Table 1's caption says).
2. The screen: "Every candidate cell of both blocks was dropped" reads as absences only, but it also
   drops raised-bog cells (S1 Text: 21 of 1,137 Norwegian; Fig 1 caption).
3. "typical raised bog region" used in the Norway block before region IV is defined in the Europe block.
4. The dissolve sentence ("report on these contiguous units") made the reader think the polygon, not
   the cell, enters the model.
5. The forward reference to "the model-free analysis below" (minor).

JV fixed points 1 (S2 Fig link, as `@fig-natura2000`), 3 and the screen wording (point 2 of the outside read) in f9bef0c; block 967 -> 959. Not re-rendered after this commit.

## Step 6: "absence" sweep outside the block (2026-12-18)

The definition (in *Three classes*): an *absence* is a cell of either of the other two
classes; where only one class is meant, name it; neither "background" nor "non-bog".
Searched `ms/ms.qmd` (body, captions, Supplement) and the labels drawn by
`ms/make_figures.R`. Reported to JV, **nothing changed**. Line numbers as of 3684fd6.

**Out of line with the definition (for JV to decide):**

| # | Where | Text | Issue |
|---|---|---|---|
| A1 | M10 *Partitions and cross-validation arms*, l. 809 | "false-positive rate (the share of non-bog cells predicted raised bog)" | "non-bog", which the definition rules out; the defined word is "absences" |
| A2 | R *Cross-validated skill*, l. 949 | "calling ... of non-bog cells (other peatland and non-peat) raised bog" | same; the gloss in parentheses is the definition of absence |
| A3 | @tbl-cv caption, l. 961 | "the share of non-bog cells predicted raised bog" | same |
| A4 | Fig 4 caption, l. 996 | "share of non-bog cells wrongly called raised bog" | same |
| A5 | Fig 4 image (`make_figures.R` l. 1183, `metric_lab`) | "non-bog cells called bog (false positives)" | same, in the drawn figure; changing it means redrawing Fig 4 |
| A6 | R *Cross-validated skill*, l. 957 | "a model that defaults to absence outside its training range" | "absence" here is a *prediction* (any class but raised bog), not a training cell; the Discussion notes (l. 1061) repeat it |
| A7 | Fig 1 caption, l. 905 | "The European absence domain" | the term "absence domain" is not defined; the block says only that absences were drawn from region IV within the EU-27 (the caption then says so, so this may be fine) |

**Consistent with the definition (no action proposed):** *Study system* design decisions
3-4 (l. 670-671, "absence draw", used before the definition but in a list the block then
explains); model-free section (l. 757, design weights per absence); Results *Training data*
(l. 875, "European cells of the two other classes"); Table 1 caption (l. 880); Fig 2
caption (l. 920 "each absence class", l. 923); S1 Text (l. 1084-1103: "absence
candidates", "absence draw", "European absence strata"); S4 Table note (l. 1254).
Setup-chunk comments (l. 235, 272-273, 612) are code only. The "European absence domain"
in `make_figures.R` l. 601 labels a check figure (`ms/checks/`), not a manuscript figure.

**Suggestion:** A1-A5 share one fix: either use "absences" (the defined word) or "cells of
the other two classes"; A6 is a different sense (a prediction) and needs its own
word. Pending JV.

**JV decided (2026-12-18):** A1-A5 "non-bog" -> "absence" (A2's parenthetical cut); Fig 4
redrawn (`make_figures.R`, only `fig_skill_offset.png` changed). A6 and A7 stay as they are.
