# Decision table: "The climate history of today's raised bogs" (M2)

Status (2026-12-14): **for JV to decide (default ok).** 605 words, budget 300 (a guide only;
Methods is 4,736 against 2,900, so this section should give back as much as it can).

Placement: **B** body, **S** Supplement (S2 Text unless named), **C** code only, **X** cut
(said elsewhere, or self-evident). Claims are those in `claims.md`. The section exists for
**C4**. Section 4 decision: this section stays separate from the model-free description (M3).
Results "The future against the bogs' own past" (closed) already defines *unprecedented* in
plain words and reminds the reader that precipitation enters through the joint range, so
this section need not repeat its *findings*, only its *method*.
**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Paragraph 1: why and what

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| H1 | "The occupancy grid compares the future with the climates raised bogs occupy today." | C3, C4 | B, as a half-clause joined to H2 | The link to the other model-free line is what tells the reader why there are two; one clause is enough | occupancy grid (M3 defines) | ok |
| H2 | A raised bog is a landform built over millennia, so the reference that matters for its persistence is the climate it has already lived through | C4 | B | The *why* of the whole section | | ok |
| H3 | Question: share of palaeoclimate pixels holding today's raised bogs whose 2071-2100 climate none of the sites has had since they became raised bogs | C4 | B, merged with H12 (the definition of *unprecedented* is given once, with the hull) | The question and the definition say the same thing twice | pixel | ok |
| H4 | "The shares count pixels, each once, however many raised-bog cells it holds" | C4 | S (S2 *Sites* already says "distinct pixels") | *How*; the body only needs "pixels" as the unit | | ok |

## Sites, axes and records

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| H5 | The n Norwegian raised-bog cells fall in n (614) pixels of the 30 arc-second palaeoclimate grid, the unit of analysis | C4 | B, one clause | Defines "pixel", which Results and Fig 3 use; distinct from the 250 m cells | arc-second (standard) | ok |
| H6 | Climate described by bio10 and annual precipitation (bio12), because growing-season precipitation is not available for the past | C4 | B | A reviewer asks why the axes differ from the model's; spell out bio12 next to it | bio10 (allowed), bio12 (written out) | ok |
| H7 | Two records reaching the mid-Holocene by different routes, run in parallel and never combined | C4 | B | Why two numbers in every Results share | | ok |
| H8 | TraCE21k: downscaled transient climate-model simulation, centennial slices [Karger] | C4 | B | What the record is | | ok |
| H9 | TraCE21k understates HTM warmth at high northern latitudes [Karger]; at our sites its 8-6 ka summers are only 0.1 °C warmer than its last slice, against about +1.5 °C in pollen reconstructions [Seppä; Sjögren] | C4 | B, the first half (one clause: it is why a second record is needed); S the site value and the pollen comparison, with their citations | The *why* of EPOCH-2 needs only the known bias; the size of the bias at our sites is a specialist's check, and Fig 3A shows it. Spell out HTM next to the abbreviation | HTM (written out) | ok |
| H10 | EPOCH-2: pollen-based summer temperature and annual precipitation, 1° grid, millennial slices [Mauri]; warmest HTM slice at our sites 1.4 °C above about 1850 | C4 | B the description; S the value (Fig 3A shows it) | As H9 | | ok |
| H11 | Each record added as an anomaly to the CHELSA 1981-2010 climate of each pixel, after subtracting the summer warming observed between the record's reference period and 1981-2010 (Berkeley Earth; medians 0.4 and 0.5 °C); "without that step every past slice would carry the warming already observed" | C4 | B, one sentence: anomaly + the removal of observed warming + why, citing Berkeley Earth; S the reference periods and the two medians (S2 *Baseline offsets* already has both, so: X here) | The reader needs to know the past is put on today's baseline and that the warming already observed is not counted as past climate; the periods and medians are *how* | anomaly (plain: "the change from the record's own reference period") | ok |
| H12 | "The future climate is the CHELSA climate used for the projection, at the same pixels." | C4 | X (S2 *Sites* says it, more precisely: native CHELSA layers, not the 250 m surface) | Self-evident once H5 says the unit is the CHELSA pixel | | ok |

## Window and measure

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| H13 | For an assumed transition age t0, a pixel's past is its slices younger than t0, cut at the pixel's deglaciation | C4 | B (deglaciation as one clause; S2 *Deglaciation* has the source) | Defines t0, which Results and Fig 3B use | t0, deglaciation | ok |
| H14 | The bogs' past is the convex hull in bio10 × bio12 of all pixels' pasts pooled; a pixel's future is *unprecedented* if outside it: no site has had that combination since t0 | C4 | B (with H3) | The measure behind every share | convex hull -> plain words first ("the smallest region of bio10 × bio12 that encloses ..."), then "hull" | ok |
| H15 | "Pooling is generous on purpose: it credits each bog with every other bog's past." | C4 | B, moved to the limits (H20), where it is said again | Said twice now; once is enough, as a bias direction | | ok |
| H16 | t0 swept 0-10 ka in 0.5 ka steps, result reported as a function of it | C4 | B (that t0 is swept and the result is a curve); S the step (Fig 3B shows it) | The reader needs to know t0 is not fixed; the step is *how* | | ok |

## How old are the bogs?

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| H17 | A bog's age is that of its fen-to-bog transition, not its basal peat, and it varies within a bog, because domes start at a centre and spread outwards [Almquist-Jacobson; Granlund] | C4 | B, one sentence (why t0 is a range, not a date); S the within-bog detail (S2 *The age of the bogs* already says it, with more citations) | The C4 conclusion for SSP1-2.6 depends on bog age, so the reader must see why age is uncertain | fen-to-bog transition | ok |
| H18 | The dated transitions: 6.4-5.9 ka (northernmost concentric bog), about 3.7 ka and after 2.0 ka (Lofoten), 7.0-2.5 ka (south-eastern Norway); regional bounds 7.7 ka (southern Sweden), 5.7-4.5 ka (central Sweden); five citations | C4 | S the site-by-site list (moved verbatim into S2 *The age of the bogs*, which now points back to the Methods for it); B keeps one clause, "dated transitions in Norway and neighbouring Sweden span about 7.7 to 2 ka", with all five citations | The list is the evidence for the band, a specialist's check; the body needs the span and its sources. Citations are not counted, so keeping them in the body costs nothing and lets a reviewer see the sources without opening S2 | | ok |
| H19 | We take 2-6 ka as the plausible age of a typical raised-bog cell and 1-8 ka as the outer range | C4 | B | Results reads both ends of the band and the outer range | | ok |

## Limits

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| H20 | Three limits, in known directions (S2 Text): (a) centennial/millennial past against a 30-year future averages away warm decades, favouring "unprecedented", stated not corrected; (b) pooling favours "precedented"; (c) pixels share the anomalies of a few coarse cells (6 climate-model cells, 1° cells), so the shares are descriptive, not estimates with a sampling error | C4 | B (a) and (b) as one sentence: the two biases run in opposite directions; B (c) one clause ("the shares are descriptive"); S the cell count (into S2 *Limits*, which does not have it yet) | (a) is what C4's "sustained periods" wording rests on (claims.md, JV's rephrasing), and a reviewer asks it first; (b) is H15; (c) stops the reader asking for confidence intervals | | ok |

**Terms not on the allowed list:** *convex hull* (written in plain words at first use, then
"hull"; propose not adding it); *anomaly* (glossed once); *HTM*, *bio12* (written out next
to the abbreviation); *t0*, *pixel*, *ka* (defined in the section, or standard).

**Expected length:** about 280-320 words after the cut (H4, H12 out; H9-H11, H17-H18, H20
shortened; H3 merged with H14, H15 with H20). The reading tests usually add 30-50%; if they
do, the place to recover words is H18 (a clause) and H1.

**Supplement moves (verbatim, edited with the Supplement later):** H9 and H10 values with
the pollen citations, H18 list, H20 (c) cell count -> S2 Text. H4, H11 numbers, H12 and the
H17 within-bog detail are already there: cut, not moved.

## Cold-read questions for JV (optional)

1. Why compare the future with the bogs' own past, when the occupancy grid already compares
   it with where raised bogs occur today?
2. Which way does pooling the sites' pasts push the shares, and which way does comparing a
   30-year future with millennial means push them?
3. Why is the result reported for a range of ages rather than one age?
