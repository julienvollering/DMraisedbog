# Plan: treat SSP1-2.6 and SSP3-7.0 in parallel in Methods and Results

Status (2026-12-28): **plan only. Nothing in `ms/ms.qmd` or the pipeline has been changed.**
Branch `scenarios-parallel`, scratch worktree.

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
| D3 | Figure work comes last: a separate session is considering which figures are superfluous | JV, 2026-12-28 |
| D4 | The rest of this plan (structure, wording, claims) | proposed; JV to confirm |

## 3. What changes in the framing

Now: near-total loss, less if warming is milder. Proposed: **under high warming the lines of
evidence agree; under strong mitigation they do not, and the outcome is open.** Near-total loss
under SSP3-7.0 stays the firmest result.

Occupancy under both scenarios, for the 1,116 Norwegian raised-bog cells. The SSP1-2.6 column was
computed read-only on 2026-12-28 with the bands of `R/pl2_exploreOccupancy.R`; it is **not yet a
pipeline output**. The same code reproduced the pipeline's SSP3-7.0 values.

| | SSP1-2.6 | SSP3-7.0 |
|---|---|---|
| Median bio10 (today 15.3 °C) | 16.7 °C | 19.1 °C |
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

<!-- draft: Projected change, replaces l. 453, 455, 457, 479-482; l. 451-452, 454, 458-459 stay -->
> Of these X, X are still predicted raised bog in 2071--2100 under SSP1-2.6 and X under SSP3-7.0; most of the others become non-peat (X and X) and few other peatland (X and X; @tbl-transitions).
> The predicted class is the lenient criterion for loss; by the strict one (a raised-bog score that nine in ten mapped raised-bog cells reach today), no polygon persists under either scenario.
> The raised-bog score (the RF's probability for that class, read as a score; Methods) falls at X of all X polygons under SSP1-2.6 and X under SSP3-7.0, by a median of X and X on its 0--1 scale (S1 Fig).
> Under SSP1-2.6 the RF thus rules out most of the polygons at temperatures where raised bogs are no rarer in Europe than in cooler climates, though they are rarer in Norway (above).
> Over mainland Norway (without the lakes, glaciers, built-up land and cropland left out of the training data), the share of 250 m cells predicted raised bog falls from X to X under SSP1-2.6 and X under SSP3-7.0, and that of other peatland from X to X and X.

<!-- draft: Reliability, replaces l. 497-501 -->
> By the dissimilarity index, which measures closeness to training cells of any class, neither projection leaves the training data to any extent: X of the X future cells exceed the applicability threshold under SSP1-2.6 and X under SSP3-7.0, and none of the mapped raised bogs do.
> With respect to raised bogs the scenarios differ.
> Under SSP1-2.6 the mapped bogs stay within the temperatures of the training raised bogs.
> Under SSP3-7.0 most lie beyond them, among non-peat and other-peatland cells (@fig-occupancy (A), @fig-reliability (A)), so the projection is supported by labelled cells of the two other classes but is an extrapolation with respect to raised bogs.
> Recall, which tells whether a projected loss is real, cannot be tested for most of them.

Two losses to check when the drafts go in: the growing-season precipitation sentence (l. 355) is
left out because its shift under SSP1-2.6 has not been computed, and l. 357's reason for reading
Europe alone is shortened.

**Words:** the drafts take about 13 words off the passages they replace (rough count, not
`tools/ms_wordcount.R`), so the change is close to neutral; the reason to do it is clarity. The last
count was 5,158 of 5,300 for Methods + Results.

## 6. Steps

**A. Occupancy numbers**
- [ ] `R/pl2_exploreOccupancy.R`: carry the same raised-bog cells to SSP1-2.6. The modelling frame
      holds SSP3-7.0 only as its future, so read bio10 and gsp from
      `output/predictors_regional_250m_Norway_future_ssp126_EPSG3035.tif`. Add *new* columns to
      `occupancy_grid.csv`; keep `n_future_bog` and `pct_future_bog` as SSP3-7.0, because
      `fig-occupancy` reads them.
- [ ] Rerun it alone (`Rscript --vanilla tools/knit_one.R R/pl2_exploreOccupancy.R`), after checking
      that no other `Rscript` is running. Existing columns must be unchanged; the new ones must
      match section 3. No model refit and no projection rerun.
- [ ] `ms/make_figures.R`, tables and numbers only: SSP1-2.6 column in `tbl_occupancy.csv`;
      `future_bog_*` counterparts and the share warmer than any Norwegian raised bog in
      `study_numbers.csv`. `fig_occupancy.png` must come out unchanged.
- [ ] `ms/supplement.qmd`, S4 Table: one column per scenario, and its note.

**B. Text**
- [ ] JV confirms D4 and the claims.
- [ ] Results 5, 6 and 7, then the Methods scenario sentence (these need no rerun).
- [ ] Results 2 and 3, and the occupancy and study-system Methods (need A).
- [ ] Guards in `ms/_setup.R` for each new worded claim: none above 18 °C under SSP1-2.6; Europe not
      rarer at 16-18 °C; Norway rarer there; no polygon by the strict criterion under either
      scenario; all mapped bogs inside the training range under SSP1-2.6.
- [ ] Abstract skeleton (3)-(5) and Discussion points (i), (ii), (v) and (viii): the new framing and
      the disagreement (D2).
- [ ] References to the old headings: `ms/shorten/budget.csv` (the word count matches on heading
      text), `ms/shorten/claims.md`, the `REPORTED IN` headers of `pl2_compareScenarios.R`,
      `pl2_persistenceSeparation.R`, `pl2_mapReliability.R`, `pl2_restorationProtection.R` and
      `pl2_calibrationCheck.R`, and comments in `ms/_setup.R` and `ms/make_figures.R`. Comments
      only. Dated plans and ledgers stay as they are.
- [ ] Word count, audit, both renders, notebook entry.

**C. Figures: last, and not before the figure session has decided (D3)**
- [ ] Read that session's outcome first; it decides which figures exist.
- `fig-occupancy`: no SSP1-2.6 (D1).
- For that session to weigh, not decided here:
  - `fig-projection` shows SSP3-7.0 only; an SSP1-2.6 column would match the text
    (`output/pl2/rf_local_pred_brf_ssp126.tif` exists).
  - `fig-scenarios` (A) repeats `tbl-transitions`.
  - `fig-reliability` can stay SSP3-7.0 only: under SSP1-2.6 no mapped bog is beyond the training
    raised bogs.
- Until then the text cites the figures as they are, naming SSP3-7.0 where a figure shows only that.
