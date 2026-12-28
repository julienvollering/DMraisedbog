# Plan: treat SSP1-2.6 and SSP3-7.0 in parallel in Methods and Results

Status (2026-12-28): **implemented on branch `scenarios-parallel`; waits for JV's review and merge.**
Methods + Results 5,183 of 5,300 words. Where the text differs from the drafts in section 5:

- *Study system*: "most of their **area**" (share of 250 m cells), not "most of them". By polygon only
  47% become warmer than any Norwegian raised bog today under SSP1-2.6 (99% under SSP3-7.0); by cell 69% and 98%.
- *Occupancy*: raised bogs are "no rarer" in Europe at 16-18 °C, not "at least as common": the two
  bands tie at 500-650 mm (ratio 1.000).
- *Occupancy*: the precipitation sentence is kept, now for both scenarios (median gsp at the cells
  591 -> 642 and 741 mm), so nothing is lost there. The European-only reading keeps the short reason.
- *Reliability*: "none" instead of a count of 0 under SSP1-2.6.
- Extra output: `output/pl2/occupancy_future_bog_cells.csv` (bio10 and gsp per cell and scenario),
  because `ms/make_figures.R` had no SSP1-2.6 climate to read.
- S1 Fig (C): the inset shows the whole survey area, so the western bogs are visible as well as the northern.

## 1. Goal

`ms.qmd` began with SSP3-7.0 and gained SSP1-2.6 later, so SSP1-2.6 is still presented as an
add-on ("A milder scenario"). The two are now on nearly equal footing, and the organisation
should show it.

**Rule:** parallel *within each line of evidence*, not one section per scenario. Separate
scenario sections would repeat criteria, denominators and caveats.
**Order:** SSP1-2.6 first, then SSP3-7.0, as in the tables and along the temperature axis.

## 2. Decisions

| # | Decision | By |
|---|---|---|
| D1 | `fig-occupancy` stays SSP3-7.0 only, to keep it simple. The SSP1-2.6 occupancy results are reported in the text | JV, 2026-12-28 |
| D2 | The text presents SSP1-2.6 occupancy as a point of disagreement with the RF | JV, 2026-12-28 |
| D3 | ~~Figure work comes last: a separate session is considering which figures are superfluous~~ Superseded by D11 | JV, 2026-12-28 |
| D4 | The rest of this plan (structure, wording, claims) | proposed; JV confirmed. |
| D5 | `fig-reliability` is cut, with no supplement version. `fig-design` (B), `fig-occupancy` (A) and `fig-skill` already show that most mapped bogs end up warmer than any training bog; its colour ramp suggests that reliability falls steadily with warming, which `fig-skill` contradicts; its DI panel shows a null result (190 cells, not visible) that the text and S6 Table give | figure session, worked in at JV's request, 2026-12-28 |
| D6 | `fig-scenarios` leaves the main text. (A) is dropped (it repeats `tbl-transitions`); (B) moves to S1 Fig, redrawn with a zoom | as D5 |
| D7 | `fig-projection` gains SSP1-2.6: raised-bog score and predicted class for today, SSP1-2.6 and SSP3-7.0 (2 x 3 panels) | as D5; both rows kept by D12 |
| D8 | S1 Fig shows both scenarios: the score today against each future (it has SSP3-7.0 only), and the fate map from D6 in place of its present (B) | follows from D6 and the parallel rule |
| D9 | Main-text figures go from eight to six. Figures 1-6 keep their numbers | follows from D5 and D6 |
| D10 | D1 stands although `fig-projection` now maps SSP1-2.6. Its caption points to the occupancy result (text, S4 Table), so that the RF's side of the disagreement (D2) does not stand alone | JV, 2026-12-28 |
| D11 | Figures before text, so that the text cites the final figures from the start | JV, 2026-12-28 |
| D12 | Class **and** score maps in the main text: the class shows the lenient criterion for loss only, the score how far the bogs fall | JV, 2026-12-28 |
| D13 | The cool end (section 7): correct the wording of C7, C2 and l. 454; no new sentence in Results | JV, 2026-12-28 |

## 3. What changes in the framing

Now: near-total loss, less if warming is milder. Proposed: **under high warming the lines of
evidence agree; under strong mitigation they do not, and the outcome is open.** Near-total loss
under SSP3-7.0 stays the firmest result.

Occupancy under both scenarios, for the 1,116 Norwegian raised-bog cells. The SSP1-2.6 column was
computed read-only on 2026-12-28 with the bands of `R/pl2_exploreOccupancy.R` and is now a pipeline
output (same values; the median of today and of SSP3-7.0 corrected here from 15.3 and 19.1 °C).

| | SSP1-2.6 | SSP3-7.0 |
|---|---|---|
| Median bio10 (today 15.5 °C) | 16.7 °C | 19.0 °C |
| Warmer than any Norwegian raised bog today | 69% | 98% |
| Warmer than any training raised bog (18.05 °C) | 0% | 90% |
| Land at 16-18 °C / above 18 °C | 83% / 0% | 10% / 90% |
| Of which 16-18 °C with gsp < 500 / 500-650 / > 650 mm | 2.4 / 48.1 / 32.9% | 1.0 / 1.2 / 7.8% |

Design-weighted prevalence of raised bog (`output/pl2/occupancy_grid.csv`), with the number of
raised-bog cells in brackets:

| Block | gsp (mm) | 14-16 °C | 16-18 °C | Change |
|---|---|---|---|---|
| Europe | 500-650 | 0.0202% (147) | 0.0202% (118) | none |
| Europe | > 650 | 0.0136% (24) | 0.0244% (49) | 1.8-fold higher |
| Norway | 500-650 | 0.442% (780) | 0.054% (17) | 8-fold lower |
| Norway | > 650 | 0.086% (107) | 0.056% (19) | 1.5-fold lower |

- **European data are needed under both scenarios**: 69% of the cells become warmer than any
  Norwegian raised bog today even under SSP1-2.6.
- **The disagreement (D2).** The RF takes 435 of the 543 polygons (80%) out of the raised-bog class
  under SSP1-2.6, into temperatures where raised bogs are no rarer in Europe than at 14-16 °C.
  Norway's own prevalence points the same way as the RF, but on 17 and 19 raised-bog cells.
- Cross-validation cannot settle it: the RFs tested at 16-17 °C missed most raised bogs, so some of
  the SSP1-2.6 loss may be bogs the RF misses (already Discussion (ii)).
- Climate history is also conditional under SSP1-2.6 (it depends on the bogs' age).
- **Not known:** why the RF sides with the Norwegian pattern. Do not state a reason in the text.
- Compare prevalence across temperature within a block only, never between blocks (Methods).

## 4. Structure

**Methods**

| Section | Change |
|---|---|
| Study system, question and design | Motivate the European data with both scenarios |
| Predictors | Introduce the scenarios neutrally; drop "the focus of the analysis" |
| A model-free description of climate occupancy | Both scenarios; point to S4 Table for SSP1-2.6 |
| Which raised bogs persist under the milder scenario | Retitle "Which raised bogs persist". Stays SSP1-2.6 only: 3 polygons persist under SSP3-7.0, too few to compare |
| `fig-design` caption (text only) | Delete "The climate occupancy analysis uses SSP3-7.0 only." |

**Results**

| # | Section | Change |
|---|---|---|
| 1 | Training data | None |
| 2 | Where the future takes today's raised bogs, and what is observed there | Both scenarios, SSP1-2.6 in the text only (D1) |
| 3 | The future against the bogs' own past | Same content, SSP1-2.6 first |
| 4 | Cross-validated skill; Skill along the temperature gradient | None |
| 5 | Projected change at the mapped raised bogs | Both scenarios and both loss criteria; absorbs the first half of "A milder scenario"; states the disagreement (D2) |
| 6 | Which raised bogs persist, and their protection (new title) | The second half of "A milder scenario", unchanged |
| 7 | Reliability of the projection where it is read | Both scenarios: inside against beyond the raised-bog range |

"A milder scenario" disappears as a section.

**Claims** (`ms/shorten/claims.md`; JV to approve the wording)
- C3 gets an SSP1-2.6 half: at the temperatures SSP1-2.6 brings, raised bogs are as common in
  Europe as in the adjacent cooler band, but rarer in Norway, on few cells.
- C1 and C7 become a pair: loss under each scenario, in the same terms.
- C7 (D13): "the bogs that keep the class are the coolest ones" becomes "the bogs that keep the class
  are cooler today than those that become non-peat".
- C2 (D13): limited to SSP3-7.0.

## 5. Draft text

Starting points, not final wording. `X` is an inline R value.

<!-- draft: Study system, replaces l. 101 -->
> By the end of the century, most of them have warmer summers than any of them has today, under a strong-mitigation scenario (SSP1-2.6: X) as well as a high-warming one (SSP3-7.0: X), so a model trained on Norwegian data alone would have to extrapolate.

<!-- draft: Predictors, replaces l. 176 -->
> Current climate is the 1981--2010 mean; future climate is the 2071--2100 mean under two scenarios, a strong-mitigation pathway (SSP1-2.6) and a high-warming pathway (SSP3-7.0).

<!-- draft: Occupancy Methods, replaces l. 187 -->
> Before fitting any model, we asked two questions of the training data alone, under each scenario.

<!-- draft: Which raised bogs persist, replaces l. 280; l. 281 stays -->
> Enough polygons stay raised bog to compare them with the others only under SSP1-2.6.
> There we measured how well the predictors separate the polygons still predicted raised bog (X) from those that become non-peat (X), as an AUC: for each predictor alone, and for RFs trained on sets of predictors and cross-validated (S9 Table).

<!-- draft: Occupancy Results, replaces l. 354-359; l. 361-362 stay -->
> The median bio10 at the X Norwegian raised-bog cells rises from X °C to X °C under SSP1-2.6 and X °C under SSP3-7.0.
> Under SSP3-7.0, X of them become warmer than the warmest raised bog in the pooled training data (X °C, a European one); under SSP1-2.6 none do.
>
> Under SSP1-2.6, X of today's raised-bog cells move into the 16--18 °C band and none above 18 °C (S4 Table).
> The two blocks disagree about this band.
> In Europe, raised bogs are at least as common there as at 14--16 °C.
> In Norway, where the inventory is complete, they are X-fold rarer in the moisture band that receives most of the cells (500--650 mm), but on only X raised-bog cells.
>
> Under SSP3-7.0, X of the cells move into the warmest and wettest climates of the grid (above 18 °C and 650 mm; @fig-occupancy (B, C)), which Norway does not have today.
> In Europe, the design-weighted prevalence of raised bog is X-fold lower there than in the adjacent 16--18 °C band.
> In total, X of the cells land where the grid holds only a single raised bog today.

<!-- draft: Projected change, replaces l. 453-455, 457, 479-482; l. 451-452, 458-459 stay -->
> Of these X, X are still predicted raised bog in 2071--2100 under SSP1-2.6 and X under SSP3-7.0; most of the others become non-peat (X and X) and few other peatland (X and X; @tbl-transitions, @fig-projection (E, F)).
> Under SSP3-7.0, the mapped raised bogs are thus not projected to become another kind of peatland but to move into climates where the model predicts no peatland at all.
> The predicted class is the lenient criterion for loss; by the strict one (a raised-bog score that nine in ten mapped raised-bog cells reach today), no polygon persists under either scenario.
> The raised-bog score (the RF's probability for that class, read as a score; Methods) falls at X of all X polygons under SSP1-2.6 and X under SSP3-7.0, by a median of X and X on its 0--1 scale (@fig-projection (B, C), S1 Fig).
> Under SSP1-2.6 the RF thus rules out most of the polygons at temperatures where raised bogs are no rarer in Europe than in cooler climates, though they are rarer in Norway (above).
> Over mainland Norway (without the lakes, glaciers, built-up land and cropland left out of the training data), the share of 250 m cells predicted raised bog falls from X to X under SSP1-2.6 and X under SSP3-7.0, and that of other peatland from X to X and X.

<!-- draft: Reliability, replaces l. 497-501 -->
> By the dissimilarity index, which measures closeness to training cells of any class, neither projection leaves the training data to any extent: X of the X future cells exceed the applicability threshold under SSP1-2.6 and X under SSP3-7.0, and none of the mapped raised bogs do.
> With respect to raised bogs the scenarios differ.
> Under SSP1-2.6 the mapped bogs stay within the temperatures of the training raised bogs.
> Under SSP3-7.0 most lie beyond them, among non-peat and other-peatland cells (@fig-occupancy (A), @fig-skill), so the projection is supported by labelled cells of the two other classes but is an extrapolation with respect to raised bogs.
> Recall, which tells whether a projected loss is real, cannot be tested for most of them.

Figure references in the lines that stay: l. 451 cites `fig-projection` (A, D) instead of (A, C),
and l. 483 cites S1 Fig instead of `fig-scenarios` (B).

Two losses to check when the drafts go in: the growing-season precipitation sentence (l. 355) is
left out because its shift under SSP1-2.6 has not been computed, and l. 357's reason for reading
Europe alone is shortened.

**Words:** the drafts take about 13 words off the passages they replace (rough count, not
`tools/ms_wordcount.R`), so the change is close to neutral; the reason to do it is clarity. The last
count was 5,158 of 5,300 for Methods + Results.

## 6. Steps

**A. Occupancy numbers**
- [x] `R/pl2_exploreOccupancy.R`: carry the same raised-bog cells to SSP1-2.6. The modelling frame
      holds SSP3-7.0 only as its future, so read bio10 and gsp from
      `output/predictors_regional_250m_Norway_future_ssp126_EPSG3035.tif`. Add *new* columns to
      `occupancy_grid.csv`; keep `n_future_bog` and `pct_future_bog` as SSP3-7.0, because
      `fig-occupancy` reads them.
- [x] Rerun it alone (`Rscript --vanilla tools/knit_one.R R/pl2_exploreOccupancy.R`), after checking
      that no other `Rscript` is running. Existing columns must be unchanged; the new ones must
      match section 3. No model refit and no projection rerun.
- [x] `ms/make_figures.R`, tables and numbers only: SSP1-2.6 column in `tbl_occupancy.csv`;
      `future_bog_*` counterparts and the share warmer than any Norwegian raised bog in
      `study_numbers.csv`. `fig_occupancy.png` must come out unchanged.
- [x] `ms/supplement.qmd`, S4 Table: one column per scenario, and its note.

**B. Figures (D5-D13), before the text (D11)**

None of this needs step A or a pipeline rerun: `output/pl2/rf_local_pred_brf_ssp126.tif` and
`scenario_comparison_polygons.csv` hold the SSP1-2.6 values.

- [x] `fig-projection` (`ms/make_figures.R`): 2 x 3 panels, columns 1981-2010, SSP1-2.6 and SSP3-7.0.
      (A-C) raised-bog score, (D-F) predicted class. All of mainland Norway, because raised-bog
      climate also appears in the north. The caption says that the class is the lenient criterion and
      points to the occupancy result under SSP1-2.6 (D10).
- [x] The display rule of the class maps needs a fix. A 2 km block is drawn raised bog
      if any of its 250 m cells is, so the map shows 38% fewer raised-bog blocks under SSP1-2.6 and 76% fewer under SSP3-7.0, where the
      area falls by 60% and 93%. The bias differs between scenarios, so it matters more once they are
      side by side. Try shading each block by its share of raised-bog cells; otherwise give the true
      falls in the caption. JV: Forget shaing in such small maps, just report the true falls in the caption.
- [x] S1 Fig: score today against 2071-2100, one panel per scenario; fate map with the four fates of
      S10 Table, zoomed on the south-east (471 of the 543 polygons predicted raised bog today), with
      the northern bogs in an inset. Persisting and lost bogs stay mixed when zoomed, which supports
      "largely in the same regions". Say "score", not "P(raised bog)", on the axes.
- [x] Remove the `fig-reliability` and `fig-scenarios` plots and their PNGs. **Keep** in
      `ms/make_figures.R`: `rel_fut` (the bogs' offsets for `fig-skill` and the study numbers), and in
      the `fig-scenarios` section `poly_sc`, `tbl_transitions_scenarios` and all `numbers$...`.
      `pl2_mapReliability.R` stays in the pipeline (cells beyond the applicability
      threshold, in the text and S6 Table).
- [x] `ms/ms.qmd`: remove both figure blocks. Their references go when the text is rewritten (C), so
      render only after that.
- [x] `ms/supplement.qmd`, hand-typed numbers: "Figure 7" in S3 Text and "Figure 7 (B)" in the S10
      Table note become S1 Fig. "Figure 4" and "Figure 5" stay.
- [x] `ms/CORRESPONDENCE.md` (rows of the three figures and S1 Fig); `REPORTED IN` headers and
      comments of `pl2_compareScenarios.R` and `pl2_mapReliability.R`.
- `fig-occupancy`: no SSP1-2.6 (D1, D10). `fig-design`: caption only (section 4).

**C. Text**
- [x] JV confirms D4 and the claims.
- [x] Results 5, 6 and 7, then the Methods scenario sentence (these need no rerun).
- [x] Results 2 and 3, and the occupancy and study-system Methods (need A).
- [x] Guards in `ms/_setup.R` for each new worded claim: none above 18 °C under SSP1-2.6; Europe not
      rarer at 16-18 °C; Norway rarer there; no polygon by the strict criterion under either
      scenario; all mapped bogs inside the training range under SSP1-2.6.
- [x] Abstract skeleton (3)-(5) and Discussion points (i), (ii), (v) and (viii): the new framing and
      the disagreement (D2).
- [x] References to the old headings: `ms/shorten/budget.csv` (the word count matches on heading
      text), `ms/shorten/claims.md`, the `REPORTED IN` headers of `pl2_compareScenarios.R`,
      `pl2_persistenceSeparation.R`, `pl2_mapReliability.R`, `pl2_restorationProtection.R` and
      `pl2_calibrationCheck.R`, and comments in `ms/_setup.R` and `ms/make_figures.R`. Comments
      only. Dated plans and ledgers stay as they are.
- [x] Word count, audit, both renders, notebook entry.

## 7. The cool end under SSP1-2.6 (basis for D13)

Predicted class under SSP1-2.6 of the 543 polygons predicted raised bog today
(`output/pl2/scenario_comparison_polygons.csv`):

| bio10 today | Raised bog | Other peatland | Non-peat |
|---|---|---|---|
| < 14 °C | 18 | 24 | 7 |
| 14-15 °C | 83 | 4 | 68 |
| 15-15.5 °C | 7 | 0 | 184 |
| >= 15.5 °C | 0 | 2 | 146 |

About half of the coolest bogs (24 of 49) become other peatland; those that persist are mostly at
14-15 °C. The Results sentence (l. 483) is correct, because it compares them only with the bogs that become non-peat.
"Not to become another kind of peatland" (l. 454, C2) holds under SSP3-7.0 (4 of 543), less so under
SSP1-2.6 (30 of 543).
