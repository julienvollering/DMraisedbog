# Decision table: "Europe: raised-bog records from the typical raised bog region" (M5)

> **Superseded for the text it covered (2026-12-17):** the section was dissolved into "Training data: three classes in two blocks"; see `ms/shorten/ledger_trainingblock.md` (plan 4a). Decisions here stand unless that table changes them.

Status (2026-12-17): **drafted, for JV.** 357 words, budget 200 (a guide only; Methods is
4,311 against 2,900).

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
self-evident). Claims are those in `claims.md`. The section serves **C1** (the pooled
training data reach the climates Norway is moving into) and **C3** (the model-free reading
in Europe, and its caveat that the large sites without a plot record were not used).

What the rest of the paper already carries, so this section need not:
- Study system, design decision 1 (M14, not yet cut): pool European and Norwegian data so
  the model sees raised bogs and their warm-side neighbours in the climates Norway is
  moving into.
- Results "Training data" (closed): the number of European raised-bog training cells and
  their bio10 range; Fig 1 caption: presence cells before and after the land-use screen,
  and the four layers that make up the European domain.
- Results "Where the future takes today's raised bogs" (closed): the discarded large sites
  reach further into warm summers than the sites used (S1 Text); the domain is warmer than 18 °C
  over a small area *because we confined it to the typical raised bog region*.
- S1 Text, *European presences*: the discarded large sites (count, parts, area, bio10),
  site size as the summed area of the parts, presence cells not clipped to the domain.
- S1 Text, *Raised-bog mask (Europe)*, and Labels (M-pilot, closed): the mask that keeps
  unused raised bogs from becoming false absences.
- `claims.md`, text no claim needs: "European domain area and country count ... -> S1 Text".

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Paragraph 1: presences

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| E1 | Presences from the Natura 2000 habitat inventory, types 7110 (active) and 7120 (degraded, still capable of regeneration), within region IV of Tanneberger (Fig 1A) | C1, C3 | B | The source; the two type codes are what a reviewer checks. Citation TODO stays for JV | region IV | ok |
| E2 | *New:* why region IV: it keeps the European presences to the same landform as the Norwegian survey (typical raised bogs), at the cost of a small warm domain | C3 | B, one clause (new text) | Results "Where the future" names the confinement as the reason the warm domain is small, but Methods never says why we confined it. An outside reader will ask | | ok. Perhaps hint at the fact that we wouldnt trust the other criteria alone to exclude ombotrophic peatland that is not typical raised bog. |
| E3 | A site polygon delimits a protected area, not a habitat; a site reporting raised bog usually reports other habitats too, so it cannot be a 250 m presence without a rule for where in it the bog is | C3 | B, shortened to one sentence | The *why* of the two rules | | ok |
| E4 | "We used two rules, applied to whole sites (the summed area of a site's polygon parts)." | - | B "two rules, by site size"; X the parenthesis | S1 Text already says site size is the summed area of the parts | | ok |
| E5 | Sites < 1 km^2^: every cell whose centre falls inside is a presence, as for the Norwegian polygons | C3 | B | Rule 1; "as for Norway" ties it to design decision 3 (same logic in both blocks) | | ok |
| E6 | Larger sites only where a European Vegetation Archive plot of raised-bog vegetation (EUNIS Q11) pins the bog inside the site; the plot's cell is the presence | C3 | B | Rule 2 | | ok |
| E7 | Only records of data quality "good"; representativity "D" (non-significant presence) excluded | - | S (S1 Text, *European presences*, which already opens "Of the good-quality raised-bog sites") | *How*: record filters for reproduction | | ok |
| E8 | "This is deliberately narrow": discards N large sites without a plot record, which costs statistical power (S1 Text) | C3 | B, one clause, with the count; say what it buys (no presence where the bog cannot be located) as well as what it costs | Results "Where the future" relies on it as C3's caveat; Methods must say these sites exist and were left out on purpose | | ok |
| E9 | Counts by rule: small sites (sites, parts, cells); plots in large sites (plots, sites, cells; plots sharing a cell count once) | - | S (S1 Text, *European presences*) | Reproduction detail; the totals are in Results "Training data" and the Fig 1 caption | | X. Dont repeat numbers already in the body (including captions) in the S |
| E10 | After the land-use screen, X of the Y presence cells were training rows | - | X | Fig 1 caption gives both numbers; S1 Text gives the screen's loss | | ok |

## Paragraph 2: the absence domain

| # | Unit of text (current) | Claim | Proposed | Reason | Terms used | JV |
|---|---|---|---|---|---|---|
| E11 | The domain contains the whole bio10 range Norway is projected to reach by 2071-2100, the property the European data were recruited for | C1 | B, moved to the **opening** of the section, as its purpose | The *why* of the European block; the reader should meet it before the sources | bio10 | ok |
| E12 | Domain: region IV intersected with the EU-27, minus Norway; reason: Natura 2000 exists only in member states, so raised bogs elsewhere are unmapped rather than absent | C3 | B | Its reason is the same as the Norwegian footprint's (absence is informative only where the record is complete); a reviewer asks why the UK, Belarus etc. are out | | ok |
| E13 | ... intersected with the European Peatland Map's country coverage and the climate-data extent | - | B, one clause; fix the pointer "(next section)": the map is introduced in Labels, two sections on | Both are needed to label absences and give them predictors; the Fig 1 caption lists them too | | ok |
| E14 | The domain covers N km^2^ in M countries (Fig 1A) | - | S (S1 Text, *European presences*, or a new *European domain* sentence) | `claims.md` lists it as text no claim needs | | X. Not necessary with Fig 1. |

**Terms not on the allowed list:** none. *Natura 2000*, *EUNIS Q11*, *European Vegetation
Archive* and *region IV* are data sources and named classifications, each introduced with
its citation; "representativity" leaves the body with E7.

**Order after the rewrite:** purpose (E11) -> source and region (E1, E2) -> why a rule is
needed (E3) -> the two rules (E4-E6) -> what the narrow rule discards, and why (E8) -> the
absence domain (E12, E13).

**Expected length:** about 200-230 words after the cut (E7, E9, E10, E14 out; E3 shortened;
E2 new). The reading tests usually add 30-50%, so about 250-300 at close.

**Supplement moves:** S1 Text, *European presences*, gets the record filters (E7), the
counts by rule (E9) and the domain's area and country count (E14). Moved verbatim first,
edited later.

## Cold-read questions for JV (optional)

1. Why can a Natura 2000 site not simply be used as a presence, and what is done instead?
2. What does leaving out the large sites without a plot record cost, and where does that
   show in the Results?
3. Why does the absence domain stop at the EU-27 border?

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

**Departures when applying it:**
- E2 (JV's hint): the reason is given as "the two habitat types alone may not separate
  [typical raised bogs] from other ombrotrophic peatlands", with region IV delimited by
  where typical raised bogs are the characteristic mire type.
- E9 (JV: X) cut, not moved. Following JV's note on E9 (no numbers in S that the body
  already gives), S1 Text *European presences* no longer repeats the count of discarded
  large sites; it keeps their parts and area, and now opens with the record filters (E7).
- E13: the pointer now names *Labels, land-use screen and absence draw*.
- Unused setup objects `dom` and `lin_col` removed (`lin` stays: its guard still runs).
- Length: 309 after the cut, not 200-230 (about 15 of those words are the TODO citation
  placeholder, which the counter counts).

## Outside reader (step 4)

**Round 1** (309 words; (a) sure, (b) fairly sure, (c) sure). Fixed: "raised bogs and
their neighbours" (now cells of all three classes); "whole range" against "little above
18 °C" read as a contradiction; why region IV left implicit (now: the region is where
typical raised bogs are the characteristic mire type); small sites rasterised whole
contradicted the paragraph's premise (now "accepting that some of these cells are not
bog"); one presence per plot cell; "minus Norway" redundant with the EU-27 (dropped);
dangling "It"; 381 sites without a denominator (now "most of the 483 raised-bog sites of
any size", an inline sum over the audit table). 309 -> 335.

**Round 2** (335 words; (a), (b) sure, (c) fairly sure). Fixed: "in the summers" (now
"under the summer temperatures"); "its domain" (now "the European domain"); why the small
warm area is a price (the warmest projected summers are sampled from it); the denominator
of 483; whether the plot must lie inside the site. 335 -> 348.

**Open, not taken up** (for JV; reviewer-level):
- "the extent of our climate data": both readers took CHELSA to be global and asked what it
  cuts off. In `pl0_buildEUdomain.R` it is the bounding box of the 5 km working grid; if it
  cuts nothing off inside region IV and the EU-27, the clause can go (and from the Fig 1
  caption).
- Why 7110 would catch other mires when blanket bog has its own code (7130): national
  coding practice? JV's hint, not verified here.
- Why 1 km^2^ as the small-site threshold; how much non-bog the small sites bring in.
- Bias from the plot requirement: uneven EVA coverage may skew the kept large sites
  geographically and in the warm tail (S1 Text gives the bio10 of discarded and kept sites;
  Results names the warm-tail consequence).
- EVA plot location precision (coordinates coarser than 250 m).
- Whether unprotected raised bogs inside the EU can become absences (Labels and S1 Text:
  the mask includes the European Peatland Map's bog polygons; not repeated here).

**Render:** clean apart from the PLOS template's 15 pre-existing "Only two paragraph"
messages; the PDF is produced.

## S2 Fig and the reason for region IV (JV, 2026-12-17)

**S2 Fig added** (`ms/make_figures.R`, section *S2 Fig*): every Natura 2000 site reporting
7110 (end-2021 release, 1,716 sites), one point per site, coloured by data quality only
(representativity not shown); mire regions III, IV and V shaded. Cited in the body after
"other ombrotrophic peatlands". It shows 7110 reported widely outside region IV: Ireland,
north-west Iberia, Brittany and the Low Countries (region V), northern Finland (III),
central Europe, the Pyrenees, central Spain and the Carpathians. The region names in the
legend (III aapa mire, IV typical raised bog, V Atlantic bog) were from memory of
@joostenMiresPeatlandsEurope2017; JV corrected III to "northern fen" (a106672), legend redrawn.

**Key citation for E2** (JV): @joostenMiresPeatlandsEurope2017, p. 4, on Atlantic raised
bogs: they lack a marginal forest and often a lagg, their flat domes coalesce into
unconfined bog complexes, they are "sometimes difficult to distinguish from blanket bogs,
with which they can co-occur", and transitions to other raised-bog types are locally
common. Use: 7110 does not separate typical raised bogs from Atlantic raised bogs, which
grade towards blanket bogs, so the habitat code is confined to region IV. JV's note: the
lack of trees may indicate different hydrological mechanisms and climatic constraints.

**JV's question:** might Atlantic raised bogs be argued to be intermediate between blanket
bogs and typical raised bogs (especially considering @vanderveldeEmergingForestPeatland2021)?
Claude's reading, for JV to judge:
- Joosten's description supports a gradient along oceanicity: blanket bog -> Atlantic
  raised bog (treeless, unconfined, coalescing) -> typical raised bog (confined dome,
  marginal forest, lagg). That is a structural and hydrological intermediate; it does not
  by itself say they are intermediate in climate.
- The link to van der Velde et al. 2021 (as summarised in `claims.md`, C2 and C4): the
  marginal forest of a typical raised bog is the forest-peatland boundary their model moves
  under warming. A bog without that boundary may be held by a different constraint
  (surplus water rather than summer warmth), which fits JV's note. Not checked against the
  paper's text: read before citing it for this.
- For our argument the axis matters: the Atlantic bogs are intermediate along the wet,
  oceanic flank, not the warm flank Norway is moving into. Leaving them out should
  therefore cost little of the warm tail (to check: their bio10 against region IV's).
- It touches the open TODO(JV) in *Norway: a complete aerial-photo inventory*: whether
  Atlantic raised bogs are excluded from the Norwegian presences "by the region definition
  alone". Norway's west coast is region V in S2 Fig, so the same argument would apply to
  any Norwegian type-A polygons there.
- Body text unchanged so far: one clause naming Atlantic raised bogs and citing Joosten
  could replace "other ombrotrophic peatlands" if JV wants it.
