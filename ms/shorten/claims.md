# Claims the paper argues (step 1 of plan_msShorten.md)

Status (2026-12-11): **draft, for JV to approve or edit.** Worked back from the Discussion
points (i)-(ix) in `ms/ms.qmd` and the Results as they stand on `ms-shorten`.

Each claim is one sentence, with the Results subsection that shows it and the Methods
subsections it needs. A Methods subsection that no claim needs is a candidate for the
Supplement. "Results" and "Methods" columns use the current headings, abbreviated.

**JV:** write `ok`, an edit, or `drop` in the JV column. Add a claim if one is missing.

**Context** (added 2026-12-11): how the claim stands against earlier work, with the claim IDs
of the literature search (`ms/litsearch/claims.csv`). Reasons and citekeys are in "Context
notes" below.

| # | Claim (one sentence) | Results | Methods it needs | Discussion | Context | JV |
|---|---|---|---|---|---|---|
| C1 | Under SSP3-7.0, almost all of Norway's mapped raised bogs move into summers warmer than any raised bog in the pooled training data, and the model takes nearly all of them out of the raised-bog class. | Where the future takes...; Projected change | Occurrence data (NO, EU); Three classes; Labels...; Predictors; The model; Projection | (iii), (v) | extends (I3, I6, D8) | ok |
| C2 | Under SSP3-7.0, the lost raised bogs are predicted to change to ecosystems that do not actively form peat (non-peat class), not to become another type of peatland. | Projected change | Why three classes; Labels... (both blocks built the same way) | (i) | agrees with process models; new for SDMs (M1, D3) | rephrased; reworded 2026-12-28 for the two scenarios (plan_scenariosParallel.md, D4 and D13) |
| C3 | Independent of any model, raised bogs are much rarer in Europe's wet, warm (> 18 °C) climates that match the future of Norwegian raised bogs than in the adjacent cooler climates. At the temperatures SSP1-2.6 brings (16-18 °C), raised bogs are as common in Europe as in the adjacent cooler band, but rarer in Norway, on few cells. (This is the weakest line of evidence supporting C1: it rests on very few cells, from a few regions, under a presence rule that left out large warm sites.) | Where the future takes... | Model-free description; Labels... (absence draw, which the design weights undo); Europe | (i), (iv), (vii) | answers 'precipitation decides' (D1, D4, D7, I4) | rephrased; reworded 2026-12-28 for the two scenarios (plan_scenariosParallel.md, D4 and D13) |
| C4 | Under SSP3-7.0, today's raised bogs have not lived through sustained periods of their future climate in at least 8 ka (as judged by palaeoclimate records); under SSP1-2.6 some may have survived equally warm climates in the Holocene, depending on how old the individual bogs are. | The future against the bogs' own past | Climate history | (viii), (ix) | agrees, and dates it (D3, D4) | rephrased to acknowledge the possibility of uncaptured short-term climate variation |
| C5 | **Revised 2026-12-28 (JV):** The projected loss under SSP3-7.0 rests on warm places where raised bog is absent today: the production RF was trained on thousands of absence cells that warm and almost never calls them raised bog. Whether it would recognise a raised bog that warm cannot be tested. RFs trained without warm cells do not show how the production RF behaves there: they miss raised bogs just beyond their training range, call raised bog liberally near 18 °C, and less so further out. | Cross-validated skill; Skill along the temperature gradient | Partitions and CV arms; Skill along the temperature gradient | (ii) | goes against the usual expectation (D2, M3) | revised to only focus on operating point in warmth |
| C6 | The projection is well supported by labelled cells of the two other classes but is an extrapolation with respect to raised bogs, so its skill at the mapped bogs is known only in part: the false-positive rate can be read off the temperature gradient, the recall cannot. **(Second half proposed 2026-12-22)** | Reliability; Skill along the temperature gradient | Area of applicability; Projection; Skill along the temperature gradient | (ii) | standard method, one change (M4, M3) | ok |
| C7 | Under SSP1-2.6, no mapped raised bog moves into summers warmer than any raised bog in the pooled training data, but the model still takes four in five of them out of the raised-bog class. Persistence is a range set by the loss criterion (about a fifth of the polygons keep the class, none keep a typical bog's score), and the bogs that keep the class are cooler today than those that become non-peat. Whether the rest are lost is open, because the occupancy of Europe does not point that way (C3). | Projected change; Which raised bogs persist | Projection (the two loss criteria, OOB reference forest); Which raised bogs persist | (v), (viii) | contrasts with the closest projection (D9, D3) | ok; reworded 2026-12-28 for the two scenarios (plan_scenariosParallel.md, D4 and D13) |
| C8 | The map shows raised-bog-like climate, not raised bog: in the survey footprint it predicts about 100 times the mapped area. | Projected change | Projection (OOB scores in the footprint) | (v) | - | drop, this is a caveat to C1, not a cliam on its own |

## Context notes

**How the references were chosen.** Not by reading the whole library. Each claim C1-C7 was
mapped to the claim IDs of the literature search (`ms/litsearch/claims.csv`); the papers
tagged to those IDs (`library_tags.csv`, `evidence_verified.csv`) gave a shortlist of about
25. For those only, the *Key finding* and *Disagree* highlights and JV's notes in
`ms/ZoteroAnnotations/<key>.md` were read. A paper without highlights is marked *(tag only)*:
its role comes from the search's tag, not from a passage, and should be checked before it
is cited. All keys below are in `Repeat-raisedbogDM.bib`.

**For the cutting**, the line under each claim says what the context changes in the text.

**C1 - extends.** Envelope models already project shrinking peatland climate space
(`gallego-salaPeatlandsClimateChange2016`; `parviainenClimateEnvelopesMire2007`: raised-bog
limits "primarily associated with thermal factors"). The Norwegian predecessor
(`fandremTypiskHogmyrSom`) found summer temperature the strongest predictor, but its warm-side
response is truncated (JV: "presences ... concentrated to the warmest parts of the study area").
`chevalierAccountingNicheTruncation2022`: truncated single-region models predict *larger*
range changes than models given wider data, which dampen them. Our pooled model sees the warm
edge and still finds near-total loss, which is the new part. `tahituShiftingClimateBoundaries2025`
is tagged the most direct European comparison *(tag only: no usable highlight)*.
*For the cutting:* the Introduction carries the truncation argument (`chevalier...2022`), so
the Methods "Study system" need not argue it again.

**C2 - agrees with process models, new for SDMs.** `vanderveldeEmergingForestPeatland2021`
model the raised-bog-to-forest (valley-fen landscape) transition as "likely and ongoing" under
warming; `heijmansPersistentTransientTree2013`: bog vegetation is "very sensitive to temperature
increases ... likely to trigger persistent vegetation shifts". Both point to the non-peat side,
as our three classes do. Contrast on the cold flank: `kolariInferenceFutureBog2023` (bog
vegetation expanding over aapa mires with warming; JV: "very different than typical raised
bog"), which is the other-peatland -> raised-bog direction we do not report. Multi-class
ecosystem models in Norway: `naasChoicePredictorsComplexity2024`.
*For the cutting:* "Why three classes" can cite `vandervelde...2021` for the direction instead
of arguing it.

**C3 - answers "precipitation decides".** `mooreFutureCoolTemperate2002` ("Precipitation is the
vital factor") and `gallego-salaPeatlandsClimateChange2016` (water balance maintains bogs) make
moisture the expected control. Our drop in prevalence is measured *within the wet column*,
where growing-season precipitation stays high, so it is an answer to that expectation and C3
can say so. Space-for-time needs a temporal check (`lovellSpacefortimeSubstitutionsClimate2023`:
"spatial validation" and "space-time equivalence validation"); C4 is that check. Prevalence
depends on the sampled domain (`jimenez-valverdeDiscriminationCapacitySpecies2013`), which is
why the reading is design-weighted.
*For the cutting:* `lovell...2023` gives the reason for the third line in one citation; the
"Study system" paragraph on the three lines can shrink to two sentences.

**C4 - agrees, and dates it.** `mooreFutureCoolTemperate2002`: most raised bogs turned
ombrotrophic about 7-8 ka ago, and "if the conditions of 6000 years ago, including higher
temperature (around 2 °C) ... were to be restored, then a reversion of the northern peatlands
to their former scarcity is to be anticipated" (JV: "direct concordance with our ms?"). Partly:
it fits the SSP1-2.6 half, where bogs old enough to have lived through the HTM have seen
comparable summers. `edvardssonHoloceneClimateChange2013`: bog pines record HTM surface drying
in southern Sweden, and Sphagnum peat from about 7.7 ka at one site. `vanderveldeEmergingForestPeatland2021`:
peatlands formed in climates better suited than today's persist through feedbacks, which is
exactly the formation-versus-persistence gap C4 addresses in time.
`swindlesWidespreadDryingEuropean2019` (recent European peatland drying) is available but JV
was sceptical of its climate attribution.
*For the cutting:* the bog-age paragraph (dated transitions) could move to S2 Text, with
`moore...2002` as the one body citation for "most raised bogs are 7-8 ka old"; to check against
the Norwegian dates, which are younger.

**C5 - goes against the usual expectation.** Random forests are expected to extrapolate badly
(`milaRandomForestsSpatial2024`: "poorly suited for spatial extrapolation ... due to significant
feature extrapolation"), and the usual remedy is to truncate projections in non-analogue
conditions (`velazcoHowFarCan`). Our test asks *which way* the forest errs when warm labels are
withheld: further out, near 18 °C, it over-calls raised bog. The production RF, which has the warm
labels, does not. That is the new part, and it is why C5 needs its Methods.
*For the cutting:* keep the partitions and the skill curve in the body; the arm details can go
to the Supplement once the direction of the error is stated.

**C6 - standard method, one change.** DI and area of applicability: `meyerPredictingUnknownSpace2021`;
pixel-wise skill from a calibration set: `ludwigAssessingImprovingTransferability2023`.
`velazcoHowFarCan` criticises importance-weighted distances as model-dependent; JV's reply in
the annotation: an unweighted distance makes it depend on arbitrary variable choice and scaling.
Our change is to read skill on a *signed* temperature offset, with the DI as a mask only.
*For the cutting:* the largest saving. "Area of applicability" (283 words, budget 120) can cite
Meyer for the method and keep only the two departures (dynamic predictors only; bog-class
weights), with the rest in the Supplement.

**C7 - contrasts with the closest projection.** `ilterCMIP6basedProjectionsClimatedriven2026`
(German peatlands, CMIP6) found loss nearly as large under SSP1-2.6 as SSP3-7.0 (JV: "very
little difference between SSPs?"), and its top predictors are static (JV: "circular"). We find
a real difference between scenarios, and its size depends on the criterion. Process models
project more stability than envelope models (`clarkModelIntercomparisonStatistical2010`
*(tag only)*), and `vandervelde...2021` (persistence beyond the climate of initiation) suggests
the lenient criterion is nearer to persistence.
*For the cutting:* Results "A milder scenario" (536, budget 250) can lead with this contrast and
move the criterion numbers to S8 Table.

**Gaps.** No highlights yet for `tahituShiftingClimateBoundaries2025`, `clarkModelIntercomparisonStatistical2010`,
`stralbergClimatechangeRefugiaBoreal2020` (refugia, D9) or `valirantaHoloceneFenbogTransitions2016`
(fen-bog transitions, D3; the last two have no annotation file). If C1 and C7 are to be framed
against them, they need reading.

## Text that supports no claim (candidates for the Supplement or a cut)

- Norwegian other-peatland recall and the slope explanation (Results, Cross-validated skill;
  Discussion vi). A real finding, but none of C1-C8 depends on it -> S3 Table note?
- Software: package list and versions (Methods, 190 words) -> Supplement; body keeps R,
  randomForestSRC and the repository link.
- European domain area and country count; EPM composition shares; screen loss counts
  (Methods, Labels and Europe) -> S1 Text.
- The second sensitivity sentence of the climate history (raw TraCE21k, bio18) -> S7 Table
  carries it; one clause in the body.

## Open questions for JV

1. Is C8 a claim or a caveat on C1? It is listed because the Discussion (v) says it out loud.

> Its a caveat.

2. C3 and C4 together are the "three lines of evidence" argument (Discussion i). Should that
   be stated as its own claim (C0: three lines that fail in different ways agree), with C1,
   C3 and C4 as its parts? It would make the structure option "one shared Methods subsection
   for the two model-free lines" easier to decide.

   > No to its own claim. We can of course present these as parallel lines of evidence, but no need for the overhead of a separate, more abstract claim.
