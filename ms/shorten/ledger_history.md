# Decision table: Results, "The future against the bogs' own past"

Status (2026-12-14): **closed (231 -> 235, corrected count; 383 on the old count).** Decided by JV (default ok), applied, outside reader twice, JV's edits. EPOCH-2 precipitation kept in its documented unit (JV: the plausible alternatives do not change the conclusions). Originally 383 words, budget 330 (a guide
only; the Results total is 2,158 against 2,400). Values below are from the current render
(`ms/ms.html`, 2026-12-14) and are there only to help with the decisions; the text lives in
`ms/ms.qmd`.

The section exists for **C4** (under SSP3-7.0 today's raised bogs have not lived through
sustained periods of their future climate in at least 8 ka; under SSP1-2.6 some may have,
depending on how old they are). Rows support C4 unless the reason says otherwise. Reasons
for the method (anomalies, pooling, the t0 band, the three biases) stay in Methods ("The
climate history of today's raised bogs", M2) and are not repeated here.

Placement: **B** body, **S** Supplement (table named), **F** figure caption, **M** another
body section (named), **X** cut (said elsewhere).
**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Paragraph 1: SSP3-7.0

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| P1 | Both records put the warmest summers the bogs have lived through in the HTM; EPOCH-2 puts them warmer than TraCE21k by "up to about a degree" (Fig 3A) | B, shorter; HTM spelled out next to the abbreviation (abbreviation rule) | It is what Fig 3A shows and why two records are run. "Up to about a degree" is typed by hand, not an inline value: no S() key gives this difference (the `ch_htm_*` keys are each record against its own reference), so either add one or drop the number, since the figure carries it. Proposed: drop the number | ok |
| P2 | "Under SSP3-7.0 the future lies beyond both." | B | C4's headline, in eight words | ok |
| P3 | 97–99% of bog pixels unprecedented at 8 ka "even if every bog is assumed to be that old"; never below 96.6% anywhere in the outer age range (1–8 ka) under either record (Fig 3B) | B, one statement: the minimum over the outer range (both records), "at every plausible age up to 8 ka" | The two numbers say the same thing; the minimum is the stronger and simpler one, and it is what C4 rests on. Whole percent, like the other shares in the section ("at least 96%"; the guard stays at 95%) | ok |
| P4 | "Today's raised bogs in the pooled training data, Norwegian and European, contain only 7% of this future in the same climate space" | S (one sentence in the S7 Table caption, with P8) | A comparison in space, not in time: Results "Where the future takes..." already gives it (90% beyond the warmest training raised bog). The measure (convex hull of today's pooled raised bogs in bio10 × bio12) is not described in Methods, so in the body it would need a Methods sentence too. Alternative if JV wants the space/time contrast in the body: keep P4 and P8 as one sentence after both scenarios, and add the measure to M2 | X |

## Paragraph 2: SSP1-2.6

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| P5 | "Under SSP1-2.6 the answer depends on how old the bogs are." | B, lead sentence | C4's second half in one line | ok, but "the answer" is ambiguous |
| P6 | Unprecedented share at 2 ka (54–82%), 5 ka (24–36%) and 6 ka, "when the window reaches into the HTM" (7–11%) | B: the two ends of the plausible band (2 and 6 ka); X the 5 ka value (Fig 3B bracket and S7 Table carry it) | The claim needs the swing across the plausible ages, not every point on the curve. The 6 ka clause ("reaches into the HTM") says why the share drops, keep it | ok |
| P7 | The records differ most at young ages (EPOCH-2's millennial slices change later than TraCE21k's centennial ones) and agree once the HTM is in the window | B, one clause | The reader needs a reason for the wide 54–82% range at 2 ka, or reads it as noise. The mechanism (slice length) is short enough to keep | ok |
| P8 | "Today's pooled raised bogs contain 98% of the SSP1-2.6 future." | S, with P4 | As P4. (It bears on C7, but the milder-scenario section does not use it) | X |
| P9 | Sensitivities: raw TraCE21k instead of anomalies, and bio18 instead of bio12; four shares at 6 ka (98%, 92%, 9%, 2%) | B, one clause ("Neither reading changes with ... (S7 Table)"); S the four numbers | Decided in `claims.md` ("Text that supports no claim"): S7 Table holds them. Spell out bio18 next to the abbreviation; "anomalies" needs no gloss (Methods defines it) | ok, but add a brief reminder how precip enters the picture (convex hull) since the figure makes it seem this analysis is 1D |

## Figure 3 caption

| # | Unit | Prop. | Reason | JV |
|---|---|---|---|---|
| F1 | Caption (not counted in the budget) | F, unchanged except: HTM spelled out if panel A's label uses it; t0 already defined in (B) | Captions are outside the word count; the outside reader checks it anyway | ok |

## Terms the section uses

| Term | On the list? | Handling |
|---|---|---|
| HTM | no (abbreviation) | Spell out "Holocene thermal maximum (HTM)" at first use in the section |
| unprecedented | no (Methods term, italic there) | One gloss at first use: "a climate that no site among today's raised bogs has had" (the current text already does this) |
| pixel | no | Defined in Methods (30 arc-second palaeoclimate grid); keep, it is distinct from the 250 m cells |
| ka, bio12, bio18 | bio10 only | ka is standard; bio18 written out (P9); bio12 does not appear in the Results text |
| TraCE21k, EPOCH-2 | names | Defined in Methods; Fig 3 caption says which is which |

**Order (proposed).** P1–P3 (SSP3-7.0, one paragraph) -> P5–P7, P9 (SSP1-2.6 and
sensitivities). Expected length about 260–290 words before the reading tests.

## Cold-read questions (for JV, optional)

1. What does "unprecedented" mean here, and does pooling all sites' pasts make the SSP3-7.0
   result stronger or weaker?
2. Why does the SSP1-2.6 answer depend on how old the bogs are?
3. Why are there two palaeoclimate records, and why do they disagree most for young bogs?

## JV's decisions (2026-12-14)

P4 and P8 cut (X). P5: "the answer" is ambiguous -> "whether the future is unprecedented".
P9: add a reminder of how precipitation enters (panel A shows warmth only; the shares
judge warmth and precipitation together). Rewritten in 8aad074.

## Outside reader (2026-12-14, one pass)

Understood both paragraphs and the figure; answered (b) from the Results, (a) and (c) only
from Methods. Fixed:
- "since the bogs formed" -> "since the bogs became raised bogs (their assumed age, t0)":
  "formed" reopened the transition-versus-peat-initiation confusion Methods settles.
- "when the window reaches into the HTM" -> "when the bogs' past reaches back into the HTM".
- The two records are named by kind (climate-model simulation, pollen-based
  reconstruction), so the reason for two records is hinted without repeating Methods.
- SSP3-7.0: "at least 96%" did not match the figure's annotation (97–99% at 8 ka). The text
  now gives the annotated value at 8 ka "and more if they are younger"; a new guard stops
  the render if 8 ka stops being both the annotated age and the old edge of the outer
  range, or the share is lower at any younger age.
- **"The records differ most for young bogs" was wrong.** On the 0.5 ka sweep
  (`output/pl2/climatehistory_coverage.csv`, SSP1-2.6) the records agree at 1 ka (0.3
  points apart), differ by 28 points at 2 ka and most at 3–3.5 ka (44 points), and by 4
  points at 6 ka. EPOCH-2's share stays flat from 1 to 4 ka while TraCE21k's falls. Now
  stated as such, with no mechanism (see open point 1).
- "Neither reading" -> "Neither scenario's result".

Counts: 191 -> 211 (corrected counter).

**Open, for JV:**
1. Mechanism of the flat EPOCH-2 stretch. The old text said EPOCH-2's millennial slices
   "change later" than TraCE21k's centennial ones, but EPOCH-2's share steps at 1, 4, 5
   and 6 ka, not at every millennium, so slice length alone does not explain 1–4 ka
   (perhaps its 2 and 3 ka slices lie inside the hull its 1 ka slice already spans).
   Proposed: leave the mechanism out of the body unless JV knows it.

> Yes, leave it out

2. Why pooling makes the SSP3-7.0 result conservative is said only in Methods (reasons
   once, in Methods). Proposed: leave.
3. Panel A: EPOCH-2's HTM median looks only marginally above TraCE21k's peak, while the
   text says "warmer" and Methods gives +1.4 against +0.1 °C (each record against its own
   reference). Proposed: leave; the dropped "up to about a degree" was the number.
4. Figure 3: panel B's x-axis runs 10 -> 0 ka (young bogs on the right; first read
   backwards); the annotations say "bogs", the text "bog pixels"; the text's 2 and 6 ka
   values are not annotated and the 5 ka bracket is not in the text; the amber SSP1-2.6 bar,
   which overlaps the HTM, is the visual reason for the age dependence but the text does not
   point to it; panel A's fade starts at 6 ka (`T0_BAND[2]`) but reads as about 7 ka.
   Proposed: move the panel B bracket from 5 to 6 ka (`ch_ssp126_t0_annot`), so that the
   figure shows a value the text gives; the rest for JV.

> Ok, move annotation. Fade and ssp1.2-6 bar are okay as is.

5. Caption (A): "placed on the 1981–2010 climate of each pixel" is opaque without the
   anomaly step. Proposed: "added as anomalies to the 1981–2010 climate of each pixel".

> Yes, good.
Applied (c0a92bb): Fig 3B bracket moved to 6 ka; caption (A) "added as anomalies to".
Not decided by JV, left as is: panel B's reversed axis; "of bogs" in the annotations.

## Outside reader, second pass (2026-12-14)

Summaries and answers right; (a) still from Methods only (as decided, point 2). Fixed:
- Ranges ("97–99%") read as uncertainty intervals: first one now says the range spans the
  two records.
- "8 ka, the oldest plausible age" clashed with Methods (plausible = 2–6 ka; outer = 1–8
  ka) -> "the oldest age in the outer range" (the guard ties the annotated age to it).
- "younger half of that range": which range? -> "of the plausible range (2–6 ka)".
- "Neither scenario's result changes": the numbers do change (S7 Table), the conclusion
  does not -> "conclusion".
- Caption (B) "range" suggested a box -> "joint range (convex hull)".

Counts: 211 -> 223.

**Open, for JV:**
1. Direction of the records' disagreement. EPOCH-2 has the warmer HTM, yet at 2–4 ka it
   gives the *higher* unprecedented share (82% against 54% at 2 ka); the reader expected the
   opposite and nothing explains it. Consistent with point 1 above (EPOCH-2's share does
   not change between 1 and 4 ka, so its younger slices add nothing to the hull), but the
   mechanism is not established. Proposed: leave, or one clause if JV knows why.
2. Panel B annotations say "of bogs" / "for any bog"; axis and text say "bog pixels".
   Flagged by both passes. Proposed: "of bog pixels" / "for any bog pixel" in
   `ms/make_figures.R`.

## Why the records disagree at 2–4 ka (investigated 2026-12-14, JV asked)

Scratch scripts only (session scratchpad); no pipeline output written. My recomputation
of EPOCH-2's hull share from `output/pl2/climatehistory_series.csv` and the EPOCH-2 tifs
reproduces the pipeline exactly (82.4, 58.3, 10.9% at 2, 4, 6 ka under SSP1-2.6).

**Mechanism: the hull's warm edge is set by the warmest single slices, and TraCE21k has
more of them.** 376 of the 614 bog pixels have a future annual precipitation of
800–1,000 mm, with a median future bio10 of 16.65 °C. In that precipitation band the
pooled past's warmest point is:

| t0 | TraCE21k | EPOCH-2 |
|---|---|---|
| 1 ka | 16.03 °C (0.0 ka slice) | 15.91 °C (0.1 ka) |
| 2 ka | 16.63 °C (a 1.6 ka century) | 15.91 °C (0.1 ka) |
| 3 ka | 16.83 °C (a 3.0 ka century) | 15.91 °C (0.1 ka) |

TraCE21k adds ten centennial slices per millennium, and the warmest century in a
millennium is a median 0.48 °C above that millennium's mean. Its warm edge therefore
climbs past the future median by 2–3 ka. EPOCH-2 adds one millennial mean per millennium,
and its 1–3 ka means are no warmer at these precipitation values than its present. So
EPOCH-2's late-Holocene mean is warmer (median warmest slice per pixel 15.3 against
15.1 °C at t0 = 2 ka), but its hull is smaller: the averaging bias Methods names ("the
warm decades the bogs lived through are averaged away, which favours unprecedented") is
stronger for millennial means than for centennial ones. That is the reason the old text
gave ("millennial slices change later"), stated more precisely.

> Add the proposed clause:  "because TraCE21k's centennial slices include warm centuries that EPOCH-2's millennial means average away"

**Found on the way: EPOCH-2's precipitation units are doubtful.**
`R/pl2_exploreClimateHistory.R` (line 256) builds EPOCH-2's bio12 as CHELSA bio12 +
365 × `panom_ann`, floored at 1 mm, because the netCDF labels `panom_ann` "mm day-1".
At the bog pixels the anomalies run from about −12 to +9 (median −2.1 at 1 ka, −4.2 at
2 ka). In mm/day that is up to ±4,000 mm a year. As a result **2,347 of 7,051 EPOCH-2
pixel-slices (33%) hit the 1 mm floor, at every age**. The values are plausible as
mm/month or mm/yr, not as mm/day. Recomputed EPOCH-2 unprecedented shares (%):

| `panom_ann` read as | SSP1-2.6, 1 ka | 2 ka | 3 ka | 4 ka | 6 ka | 8 ka | SSP3-7.0, 8 ka |
|---|---|---|---|---|---|---|---|
| mm/day (as run) | 82.4 | 82.4 | 82.4 | 58.3 | 10.9 | 10.9 | 99.0 |
| mm/month | 76.1 | 70.4 | 69.9 | 54.6 | 13.0 | 13.0 | 99.0 |
| mm/yr | 76.2 | 70.5 | 69.9 | 54.2 | 17.9 | 17.8 | 99.0 |

SSP3-7.0 and the conclusions do not change. The SSP1-2.6 ranges would: 54–70% at 2 ka
(now 54–82%) and 7–13% or 7–18% at 6 ka (now 7–11%). TraCE21k is unaffected: its
precipitation is a ratio. **For JV:** check the unit against Mauri et al. (2015) or the
EPOCH-2 documentation before anything is rerun. A fix belongs in
`pl2_exploreClimateHistory.R` (a pipeline rerun, then `ms/make_figures.R`), not in this
branch's prose.

> Mauri 2015 shows figures with precip annomalies in mm/month, but the "“Full results are available to download as netcdf and tiff files from http://arve.unil.ch/pub/EPOCH-2_Mauri_etal_QSR.tar.gz.” carries a broken link, so I cannot check the docs. Where did we download the data?
**Where the data came from (2026-12-14):** NOAA NCEI paleo archive,
`https://www.ncei.noaa.gov/pub/data/paleo/pollen/epoch2/` (`EPOCH2_URL` in
`R/pl0_prepareEPOCH2.R`): `epoch-2.nc` and `epoch-2_uncertainties.nc`. The directory's only
documentation, `epoch-2-readme.txt`, also says "Annual precipitation: panom_ann, mm day-1"
(and mm day-1 for the other precipitation variables), with no reference period or scale
factor. So both labels say mm/day, while the values (−12 to +9 over Norway) only make sense
at the scale of the paper's figures in mm/month. Not resolved from the documentation: the
test is whether the netCDF values match, in magnitude, the Pann anomaly maps in Mauri et al.
(2015) at the same slice. Not fetched: `epoch-2.txt` and the study page
(ncdc.noaa.gov/paleo/study/18317; NCEI timed out).

**JV (2026-12-14):** "stays flat" reads wrong against Fig 3A (it described EPOCH-2's
*share* in panel B, not its temperatures). Rewritten to say what panel B shows and why:
TraCE21k's past already includes single warm centuries that EPOCH-2's millennial means
average away, so fewer pixels are unprecedented under TraCE21k; the records agree once the
HTM is included. The direction holds under every precipitation reading tested
(TraCE21k 54% / 39% at 2 / 3 ka against EPOCH-2 70–82%).

**EPOCH-2 units, magnitude check against Mauri et al. (2015) Fig 6** (JV: colour scale
−2.5 to +2.5 mm/month, Europe and North Africa, 1–12 ka). Over the full EPOCH-2 domain
(`epoch-2.nc`, 1° grid, 12° W–51° E, 28–72° N), half the grid cells lie outside ±2.5 in
most slices; 5th–95th percentiles about −5 to +7 from 6 ka on (−9 to +5 earlier). So the
netCDF values run 2–3 times past the figure's scale (the figure may clip its ends, but not
half the map). Neither mm/day (values ×30 too large on the figure) nor mm/month fits
cleanly; the README and netCDF both say mm/day. What is clear: read as mm/day, a third of
the bog pixel-slices floor at 1 mm, and every smaller unit (mm/month, mm/yr) gives nearly
the same shares (70% at 2 ka; 13–18% at 6 ka), because precipitation then barely moves
the hull. Suggestion for the pipeline (JV's call): ask the authors, or treat the unit as
unknown and report EPOCH-2 on the smaller-unit reading with the as-run one as a sensitivity.


**JV (2026-12-14), closing:** keep EPOCH-2 precipitation in the documented unit (mm/day), even if unlikely; the more plausible units were checked and do not change the conclusions. Section closed with the current numbers.
