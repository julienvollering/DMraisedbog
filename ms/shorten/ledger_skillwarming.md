# Ledger: Results, "Skill against warming beyond the training bogs" (R5)

Status (2026-12-14): **closed (186 -> 282).** Known fixes, outside reader twice, JV's notes and edits, a reader on the new opening. Under budget (186 words on the corrected count,
budget 300), so no full decision table (plan, section 3 table): known fixes, then the
outside reader. The section exists for **C5** (the forest calls more cells raised bog in
warm climates and ranks them about as well) and gives **C6** its warm-bin skill.

## Known fixes, applied without a decision table (ff8c243, 186 -> 201)

- False-positive rates as percentages, as R4 writes them (`bcp()` helper beside `bci()`).
- R4's "extends the raised-bog label" shrunk to a back-reference ("As in the held-out
  warmest partition ...").
- Terms: "operating point" (not on the list) and "signed temperature offset" replaced by
  plain words and the list's "offset from the training bogs"; "argmax operating point"
  out of the Fig 4 caption.
- Bins 6 and 7 were skipped (the text went from bins 1-5 to the warm bin): now "beyond
  +0.5 °C the false-positive rate rose in every bin".
- Nested parentheses around the warm-bin AUC removed; "only 4 of the five" -> "four".
- Guards (no-inline-conditionals rule): every bin scored by four forests; false-positive
  rate rising in every bin from bin 5; the mapped bogs' SSP3-7.0 median offset inside the
  warm bin.

## Cold-read questions (for JV, optional)

1. What happens to the model's skill as climate gets warmer than the training bogs?
   (Expected: it calls raised bog more readily, both rightly and wrongly; ranking holds.)
2. Why is the warm bin's higher recall not a sign that the model is more reliable there?
3. Where do the mapped raised bogs sit on the offset axis today and in 2071-2100?

## Outside reader, first pass (2026-12-14)

Summaries right; (a) from the section alone, (b) the position yes but not why it matters,
(c) only implied. Fixed:
- "how readily called" vs "how well ranked" undefined -> named: recall and false-positive
  rate against AUC.
- Intervals not said to be intervals -> "95% intervals"; "wide, in the warm bin as
  elsewhere" (bin 4 is narrow) -> "most are wide".
- "Warm bin" read as bins 6-8 -> "the warmest bin (the warm bin, ...)".
- **"Stayed within the range of the other bins" read as generous:** the warm-bin AUC (0.69)
  is close to the three coldest bins but below bins 4-5 (0.76-0.81). Now said, guarded;
  the closing sentence reads "as in the coldest bins", not "cooler bins".
- Mapped polygons vs training cells unclear -> "polygons of the Norwegian survey, measured
  against the production model's training bogs (Norwegian and European)"; "beyond the
  warmest raised bog of the pooled training set" (the reader saw 86% here against Methods'
  98% "warmer than any Norwegian training bog").
- Why the position matters -> "inside the warm bin, where the false-positive rate is
  highest" (guarded). R1 gives the consequence (the warm bin's recall attaches to them).

Counts: 201 -> 231.

**Open, for JV (not changed):**
1. Recall fell from bin 5 to bin 6 (45% -> 33%); the text claims a monotone rise only
   for the false-positive rate. Proposed: leave.
2. The warm bin spans +1.2 to +6.6 °C; how many held-out bogs lie near +3.1 °C, where the
   mapped bogs sit? A reviewer question about the bin width. Proposed: leave (S5 Table;
   Discussion).
3. The leave-one-partition-out curve and the macro AUC are in Fig 4 but not in the text;
   Methods says the leave-one-partition-out curve has a different shape. Proposed: leave
   to the caption.
4. Fig 4 caption says the current offsets "lie near zero"; the text gives -0.4 °C.
   Consistent, left.

## Outside reader, second pass (2026-12-14)

Summaries right; (a) from the section, (b) position yes, (c) still inferred. Fixed:
- "57% (0-77%)" read as a range -> point values first, then "(95% intervals 0-74% and
  0-77%)" (`bint()` replaces `bcp()`).
- (c) and why the future position matters -> the warm bin is "where the forest calls
  raised bog most readily, rightly and wrongly" (guarded: highest false-positive rate).

Counts: 231 -> 240.

**Open, for JV (not changed), adding to the first pass's list:**

5. Why each bin is scored by only four of the five forests is not explained (S5 Table's
   "Train-test pairs" column neither). Methods (M10) could say it in a clause; the
   Results can't without guessing.

> It because the forest trained on the warm data (1 of 5 CV partitions) is not included, right? Perhaps we should explain the wide bins in terms of "few forests" to avoid unncessary confsion?

6. AUC peaks in bin 5 (0.81) and is equally low in bins 6-8 (0.66-0.69); "about as well
   as in the coldest bins" is true but the reader felt it hides that the warm side is
   worse than the middle. The previous sentence states the drop from bins 4-5.

> Ok to leave since stated in previous sentence.

7. Lower interval bounds of 0% sit under a trend read from point estimates; with four
   clusters, is any bin difference distinguishable from noise? Reviewer question.
8. Reviewer: does a 36% warm-bin false-positive rate make the projected loss
   conservative? Discussion (ii).
9. Fig 4 caption names SSP1-2.6; the text does not. Left to the caption.

10. Difference from previous section canbe hard to articulate.

> JV: I thikn we should start this section with a quick reminnder of the conceptual difference in the way skill is evaluated in this section. In my mind, this section is sort of a pixel-wise version of the CV...
## JV's notes (2026-12-14), applied

- Point 5: JV's reading (the warm-trained forest is missing) holds for the warm bin: a
  bin's forest count is the training partitions whose held-out cells land in it
  (`pl2_fitErrorProfiles.R`, `n_models`); the warmest-partition forest scores only colder
  partitions, the coldest-partition forest only warmer ones (missing from bin 1), and
  the middle bins each miss some other forest. As JV suggested, the text now says "only
  a few of the five forests" and that the intervals resample forests; guard relaxed to
  at most four.
- Point 6: left (the drop from bins 4-5 is stated in the sentence before).
- Point 10: the section now opens with what it does differently from the previous one
  (whole held-out partitions there; here each held-out cell placed by its offset and
  skill scored in eight bins, so it can be read wherever a projected cell lies): a
  pixel-wise version of the cross-validation.
- Points 1-4, 7-9: no note, left as proposed.

Counts: 240 -> 292 (budget 300).

## JV's edits (2c6fc3e) and closing (2026-12-14)

JV cut the warm-bin intervals from the prose (Fig 4 and S5 Table carry them; `bint()`
dropped, d10337b) and the 86%-beyond-the-warmest-bog clause (it stays in "A milder
scenario"; "Reliability" says "most of the mapped raised bogs lie beyond the warmest
training bog" and points to the figures).

**Reader on the new opening (one pass):** got what the section does differently, the
"why" only on second reading. Flagged "places ... by its offset" (sounds spatial), offset
of what variable (bio10 not named until later), "the forest that scored it", "read
wherever a projected cell lies on the same axis" (vague), and one sentence doing three
jobs. Rewritten as three sentences: partitions before; each held-out cell given its
offset, defined as how much warmer in summer (bio10) it is than the median raised bog its
forest was trained on; skill per bin, so a projected cell's skill can be looked up from
its own offset. Not taken up: why the pairwise arm (Methods, M9).

Cold-read questions not answered (JV closed after edits).

Closed at 282 words. Results total 1,730 against 2,400.
