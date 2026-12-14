# Decision table: Results, "Where the future takes today's raised bogs, and what is observed there"

Status (2026-12-14): **closed (405 -> 363).** Decided by JV (default ok), applied, outside reader once, JV's edits in two rounds; cold-read questions 2 and 3 answered (pass; on 2, Norway has no cells above 18 °C rather than zero prevalence there). Originally 405 words,
budget 350 (a guide only; the Results total is 2,200 against 2,400). Values below are from
the current render (`ms/ms.html`, 2026-12-11) and are there only to help with the decisions;
the text lives in `ms/ms.qmd`.

The section exists for **C3** (model-free: raised bogs are much rarer in Europe's wet, warm
climates that match the Norwegian bogs' future, and this is the weakest line of evidence)
and sets up **C1** (the bogs move beyond the warmest training raised bog). Rows support C3
unless the reason says otherwise.

Placement: **B** body, **S** Supplement (table named), **F** figure caption, **M** another
body section (named), **X** cut (said elsewhere).
**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

## Figure 2 (decided by JV in conversation, 2026-12-14; applied in `ms/make_figures.R`)

| # | Unit | Prop. | Reason | JV |
|---|---|---|---|---|
| F1 | Panel B split into a Norway and a Europe facet on one fill scale | Europe only; Norway's numbers in the table (see T1) | The blocks' prevalences are each weighted to their own landscape and are not compared; the shared scale washed Europe's grid out, and the claim is read within Europe, since Norway does not reach 18 °C | ok (JV) |
| F2 | "future bogs: x%" printed in every cell, in both facets | Own panel C: the same grid, filled red by the share of future raised-bog cells; panel B keeps the green prevalence. One shared y-axis title, legends centred under their panels. (Outlines, label boxes and red discs were tried and dropped: boxes within boxes) | The main message (75% land where 1 of 4,646 cells is a raised bog) should read without small text; one variable per grid is the cleanest; the share belongs to the future cells, not to a block | ok (JV, V2) |
| F3 | Prevalence printed in each cell (e.g. 0.027%) | X (fill colour and legend carry it; exact values in the table and S4 Table) | Less text per cell | ok (JV) |
| F4 | Caption, panel B: the design-weight formula; "per band and block" | F, rewritten: B (Europe's prevalence) and C (share of future cells); weighting by pointer to Methods | The formula is in Methods ("Model-free description") and in the table caption; give it once | ok |

## The table (tbl-occupancy)

| # | Unit | Prop. | Reason | JV |
|---|---|---|---|---|
| T1 | Table 2: wet column, Norway and Europe, with the future share | S (merge into S4 Table, the full grid) | With the redrawn Fig 2B and 2C, Europe's wet row and the future shares are in the figure; what the table adds is Norway's wet column, which is one sentence of text (P5). One body table fewer | ok |
| T2 | Table caption: the design-weight formula | X with T1 (S4 Table keeps it) | Said in Methods | ok |

## Paragraph 1: how far the bogs move

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| P1 | "This section is exploratory and uses SSP3-7.0 throughout; it is not repeated under SSP1-2.6, which is compared with it below" (31 words) | B, one clause ("Under SSP3-7.0, ...") ; X "exploratory" | "Exploratory" does not tell the reader what is meant (Methods says "model-free", which is the point). The pointer to the milder scenario is the reader's real need; half a clause | ok |
| P2 | Median bio10 at the 1,116 Norwegian raised-bog cells: 15.5 -> 19.0 °C (range 14.8–20.1); 90% become warmer than the warmest raised bog in the pooled training data (18.0 °C, a European one) | B | C1's number; the only place it is stated with its reference point | ok |
| P3 | Growing-season precipitation shifts too, by 1.03 SD of its spread in the pooled frame (mean over Norwegian training cells, all classes), "so moisture is not held constant" | B, shorter; X the parenthesis | It is the reason the next paragraph reads the drop at constant moisture (the wet column). The parenthesis (which cells the mean is over) is Methods detail; "standard deviations of its spread in the pooled training frame" -> "standard deviations" | ok |

## Paragraph 2: what is observed where they go

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| P4 | "The climates the bogs are moving into are already sampled, by the European block" | B, as lead sentence | The paragraph's claim in one line; plain | ok |
| P5 | Norway does not reach 18 °C today; Norway's wet-column prevalence 0.086% (14–16), 0.056% (16–18) | B, one clause, numbers X | Says why the reading is European. The Norwegian numbers support no claim (the blocks are not compared; Norway has no > 18 cell); they go with T1 to S4 Table | ok |
| P6 | Wet column holds 83% of the future raised-bog cells; Europe's prevalence 0.014% (14–16), 0.024% (16–18), 0.00075% (> 18) | B: the 83%, and 16–18 against > 18 only; X the 14–16 value | The figure now shows the whole grid; the text needs the comparison C3 rests on, not every cell | ok |
| P7 | 75% of the future raised-bog cells fall in the > 18 wet cell, where 1 of 4,646 training cells is a raised bog: a 33-fold drop from the adjacent band at constant moisture, "with the moisture that raised bogs need still present" | B; X the last clause | C3 itself. The last clause repeats "at constant moisture" | ok |
| P8 | The share of the future cells that fall in the > 18 middle-moisture cell (15%, 0 of 111 raised bogs) | B, new clause (optional) | The figure makes it visible: 90% of the future cells land in cells with at most one raised bog. Adds about 15 words | ok |

## Paragraph 3: why this is the weakest line

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| P9 | "The drop rests on few raised-bog cells" | B | C3's caveat, part 1 | ok, but "the drop" at the start of new paragraph is ambiguous |
| P10 | Presence rule: the large protected sites without a plot record (not used) reach 19.5 °C (one interior point per polygon), against 17.6 °C (small sites) and 18.1 °C (plot-confirmed) (S1 Text) | B: 19.5 °C against the warmer of the two retained maxima (18.1 °C, same measure); S: the other maximum and "one interior point per polygon" (S1 Text already holds them) | C3's caveat, part 2. One like-for-like contrast is enough: sites warmer than the retained ones were left out by the rule. (Not against the 18.0 °C of P2, which is measured per cell, not per polygon) | ok |
| P11 | Warm evidence entirely European and clustered: the 4,919 cells above 18 °C lie in 18 one-degree squares (Massif Central, Jura, Alpine foothills, Bohemian belt), 61% in three; "so the effective sample size is far below the cell count" | B, shorter; regions kept; "effective sample size" rewritten | C3's caveat, part 3 (and Discussion iv). "Effective sample size" is not on the term list: "so the cells are far from independent observations" | X the effective sample size clause -- discussion material. Perhaps a mention of the EPM region filter, which partly accounts for the geographic restriction? |

**Order (proposed).** P1+P2+P3 (how far, one paragraph) -> P4, P5 clause, P6, P7, P8 (what is
observed) -> P9–P11 (why it is the weakest line). Expected length about 280–320 words.

**Terms not on the allowed list:**
- *occupancy grid*: used in Results and the Discussion notes, defined nowhere by that
  name. Proposed: "the grid of temperature and moisture bands (Fig 2B)" at first use, then
  "the grid".
- *effective sample size*: rewritten (P11).
- *wet column*: plain enough once the grid is named; define in the same clause ("the wettest
  band, above 650 mm").
- *design-weighted prevalence*: allowed after its definition in Methods.

**Methods consequences (M3, "Model-free description of the projection problem"):** it holds
the grid bands, the weight formula and why the blocks are not compared, so F4, T2 and P5
lose nothing. Its "exploratory ... SSP3-7.0 alone" sentences (lines 662–663) duplicate P1;
when M3 is cut, keep the scenario sentence there or here, not both. If T1 moves to S4 Table,
M3 should point to Fig 2B instead of the table.

## Cold-read questions for JV (step 4, optional)

1. Where in climate space do most of today's Norwegian raised bogs end up under SSP3-7.0,
   and how common are raised bogs there today?
2. Why is panel B European only?

> JV: so that it can be compared to panel C, which mostly operates in the warmest band, but which has zero prevalence in Norway.

3. Name two reasons this line of evidence is weak.

> The presences from Europe might be too restricted because of filtering, and the whole exercise has limited geographical space to support it.

## Where the text is

Only in `ms/ms.qmd`. Figure: `ms/make_figures.R`, section "Fig 2: climate space and
occupancy". Rewrite: the commit after "JV's decisions: ledger_occupancy"
(`git log --oneline -- ms/shorten/ledger_occupancy.md`). 405 -> 384 words, above the
280–320 expected: P8 and the region clause (P11) were added, and P1, P3 and P4 kept as
whole sentences.

**Departures from the table when applying it:**
- T1: the table chunk was deleted, not merged: S4 Table already holds every column of it
  for both blocks.
- P9 (JV: "the drop" ambiguous): the paragraph now opens "The low prevalence above 18 °C".
- P10: the ledger said S1 Text already held the maxima; it did not. The sentence (all
  three maxima, "one interior point per polygon") was added to S1 Text, *Data
  processing*, *European presences*. The body reads 19.5 against 18.1 °C "for the sites
  that were used"; a guard in the setup chunk stops the render if the small sites ever
  become the warmer retained set.
- P11 (JV: mention the region filter): read as the domain's two filters, the typical
  raised bog region (region IV) and the country coverage of the European Peatland Map.
  JV to check that both are meant.
- P8: "none of 111" is a fixed word, with a guard; the 90% is `fut_sparse` (future share
  in European grid cells with at most one raised-bog cell).

## Outside reader (2026-12-14, one pass)

Understood all three paragraphs and the figure's main message. Fixed (commit after the
rewrite): "future range"; precipitation "rises", with its reference (mean over the
Norwegian training cells; guard on the sign); "stay" -> "fall in"; "cell" no longer used
for grid units in the prose; the 19.5-against-18.1 contrast, which read as a clash with
the 18.0 °C warmest training bog, is now a like-for-like difference ("about 1.4 °C further
into warm summers"); Fig 2B caption says why the shading does not follow the printed
counts, and that Norway is in S4 Table. The fixes cost words (384 -> 409).

**Open, for JV:**
1. "What the clustering implies" and "evidence of absence or absence of evidence": the
   reader wanted one closing sentence. JV ruled the sample-size clause Discussion material
   (P11); same here? Proposed: leave to Discussion (iv).
2. Panel A draws Norwegian and European raised bogs in one green, so the move from today's
   Norwegian bogs to their red future positions cannot be seen. Option: Norwegian bogs in a
   darker or outlined green. Proposed: yes, if JV wants the arrow of the story in A.
3. "large protected sites without a plot record" and "typical raised bog region" are
   Methods terms the reader could not place; both are defined in Methods ("Europe").
   Proposed: leave.

## After JV's edits (2026-12-14)

JV: open point 1 -> Discussion; point 2 -> prototype (two versions shown, not yet
adopted); asked for an authors' map to verify the place names.

**Place names checked** (`ms/checks/warm_evidence_map.png`, built by the "Author check"
section of `ms/make_figures.R`): the two largest squares (#1, #2, half the warm cells) are
the Bresse and Dombes lowlands between Lyon, Bourg-en-Bresse and Dijon, west of the Jura,
not the Jura; #3, #5 and #13 are the eastern Massif Central (correct); #4 is the Alpine
foreland around the Chiemsee and Salzburg, with the one raised bog (correct as "Alpine
foothills"); #6-#8 are partly the Alpine foreland around Linz and partly the southern
edge of the Bohemian Massif. The same list is in the printed caveat of
`R/pl2_exploreOccupancy.R` (line 391). For JV to word.

**Reported, not fixed (JV's edits):**
- "In total, 90% ... land where the grid holds only a single raised bog today": the 15%
  in the middle moisture band above 18 °C is no longer in the text, so the 90% cannot be
  traced from the 83% before it. "Only a single" is true of the two > 18 °C bands taken
  together (1 + 0), but `fut_sparse` sums grid cells with at most one raised bog each, so
  the wording and the number could part if the data change. The guard for "none of 111"
  now protects text that is gone (harmless).

## JV's answers (2026-12-14)

- The 90% sentence stays as JV wrote it.
- Panel A: prototype (b) adopted. Raised bogs light green (Europe) and dark green
  (Norway), faint red lines from each Norwegian raised-bog cell to its future climate.
- One-degree squares were a convenience of `R/pl2_exploreOccupancy.R` (a clumping
  summary), unrelated to CHELSA's resolution, and "18 squares" invited reading the warm
  evidence as 18 climate observations. Replaced (JV) by the area of the European domain
  warmer than 18 °C (candidate cells of the absence draw above 18 °C plus the raised-bog
  cells there, 250 m cells): about 9,200 km², "a small part of central Europe" with a
  pointer to Fig 1A. This also removes the wrong "Jura". The setup no longer reads
  `occupancy_warm_evidence_cells.csv`. 349 -> 364 words.
