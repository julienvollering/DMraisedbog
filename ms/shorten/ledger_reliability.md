# Decision table: Results, "Reliability of the projection where it is read"

Status (2026-12-11): **closed (266 -> 221).** Decided by JV, applied, outside reader twice, JV's edits; the cold-read questions below were not answered (JV closed the section after the edits). 266 words, budget 200 (a guide only; the Results
total is 2,257 against 2,400). Values below are from the current render (`ms/ms.html`) and
are there only to help with the decisions; the text lives in `ms/ms.qmd`.

The section exists for **C6**: the projection is well supported by labelled cells of the
two other classes but is an extrapolation with respect to raised bogs, and the skill that
can be attached to the mapped bogs is the warm bin's, with a wide interval. Rows support
C6 unless the reason says otherwise.

Placement: **B** body, **S** Supplement (table named), **F** figure caption, **M** another
body section (named), **X** cut (said elsewhere).
**JV:** write `ok` or your own placement in the JV column.

This table is narrower than the earlier ones: claim and terms are not columns (the claim is
C6 throughout; terms are listed below the tables).

## Paragraph 1: distance in all predictors against offset in summer warmth

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| A1 | 47 of 4,911,929 future cells exceed the applicability threshold (2.16; SSP1-2.6: none); 0% of mapped-bog polygons do | B; X (threshold value) | The finding. The threshold value is in Methods and the Fig 7 caption. Write "none of the 563 mapped raised bogs" with a guard (no-inline-conditionals rule), and name the population as elsewhere in Results | ok |
| A2 | "Optimistic in a specific way": the index measures distance to *any* training cell; the bogs' future climate is close to European non-peat and other-peatland cells, not to raised bogs | B (finding); M (Methods, Area of applicability: that the index ignores class) | How the index works is Methods. The finding has no number in the body: give one, or point to where it is shown | ok. (that the bogs' future climate is close to European non-peat and other-peatland cells is easily deduced from figure 2) |
| A3 | On the signed temperature axis the same cells sit beyond the warmest training bog (Fig 7A) | B, shorter | The 86% is already in "Skill against warming", so point to it, don't repeat it. "The same cells" is unclear: domain cells, or the mapped bogs? | ok |
| A4 | "The two layers say different things and both are part of the answer": supported by the two other classes, extrapolation for raised bogs | B, as the lead sentence; merged with A2 | This sentence is C6 itself. At present it comes last and repeats A2 | B, but I'm not sure it should come first. It could also conclude the paragraph with "In other words, the projection is well..." |

## Paragraph 2: the expected-skill layer

| # | Unit (current) | Prop. | Reason | JV |
|---|---|---|---|---|
| B1 | Warm bin's recall over the south-eastern and coastal lowlands; cold bin's over the mountains and the north (Fig 7B) | F | Describes the map. No claim rests on it | ok |
| B2 | At the mapped bogs: expected recall 0.57 (0.00–0.77) future against 0.22 today; false-positive rate 0.36 against 0.05 | B (one clause: "the warm bin's values"); X (repeated numbers); see note | The future values are the warm bin's by construction (cells beyond the last bin inherit it), so they repeat "Skill against warming" word for word | pk |
| B3 | The operating point favours calling raised bog, so the non-peat verdict at these polygons is stronger evidence than it would be from a neutral operating point | M (Discussion ii), or B as one plain clause | Interpretation, which by the rule in the milder ledger (P8) goes to the Discussion. "Operating point" is not on the term list | M as proposed |
| B4 | The interval is wide (0.00–0.77), so the verdict is weaker than the point estimate suggests | B, merged with B2 | The interval is stated twice. Its width is part of C6; give it once | ok |

**Note on B2, today's 0.22 (for JV).** Today the mapped bogs sit in bin 4, where the
pairwise models recovered fewer raised bogs than in the warm bin. A reader can take "0.57
in future against 0.22 today" to mean the model is *more* reliable in the future, which is
the opposite of C6. It is the operating point that moves (C5), not trust in the map. Options:
(a) drop the present-day values from the body (S5 Table already has bin 4); (b) keep them and
say in one clause that recall rises because the forest calls raised bog more readily, with
the false-positive rate rising alongside it. Proposed: (a).

> JV: I agree with (a).

**Order (proposed).** A4+A2 (C6, in one or two sentences) -> A1 (the index: almost nothing
beyond the threshold) -> A3 (the offset: beyond the warmest training bog) -> B2+B4 (the warm
bin's skill, wide interval) -> B3 if kept. Expected length about 150–190 words.

**Terms not on the allowed list:**
- *false-positive rate*: defined in the Table 3 caption. Proposed: add it to the list, as
  the partner of recall. JV: yes, allowed.
- *operating point*: proposed to rewrite (e.g. "in this climate the forest calls raised bog
  readily").
- *expected-skill layer*, *signed temperature axis*: proposed to use the list's term,
  "offset from the training bogs", and to say "expected recall" for the layer.
- *applicability threshold*: covered by "dissimilarity index, area of applicability", which
  is allowed after its definition in Methods.

**Methods consequences (for M1 / M4 in the plan's order):** if A2's class-blindness moves
to "Area of applicability", that section gains a clause. "Projection and reliability
mapping" already says that cells beyond the last bin inherit the end bin's values, which is
what makes B2 a repeat.

## Cold-read questions for JV (step 4)

1. By the dissimilarity index, is the future climate of the mapped raised bogs outside the
   training data? Is it outside the climate of the training *raised bogs*?
2. What recall can be attached to the projection at the mapped raised bogs, and how far can
   it be trusted?
3. Does the model become more reliable at the mapped bogs in the future than today?

## Where the text is

Only in `ms/ms.qmd`. Rewrite: the commit after this ledger's "JV's decisions" commit
(`git log --oneline -- ms/shorten/ledger_reliability.md`). 266 -> 186 words.

**Departures from the table when applying it:**
- A4: put last, as "In other words, ...", following JV's note.
- A2: the body keeps the finding with a pointer to @fig-occupancy (A) (JV); the
  class-blindness went to Methods, "Area of applicability", as one sentence.
- B3: moved into Discussion note (ii) with the warm-bin false-positive rate as its number.
- New guards in the setup chunk: no mapped raised bog beyond the applicability threshold
  under SSP3-7.0 (prose says "none"), and the reliability summary covers the same 563
  polygons as the rest of Results.

## Outside reader (2026-12-11)

**First pass:** got a and b right; c only by inference ("no, the false-positive rate rises
too"), and noted that a reader could misread the section as "recall improves". Fixed
(186 -> 192):
- "In other words" did not follow without the Methods sentence on class-blindness. The
  index sentence now says, in one clause, that the index measures closeness to training
  cells of any class. *Departure from A2* (JV: "how the index works is Methods"): this one
  clause is the bridge the conclusion needs.
- "see Skill against warming" -> @fig-skill (its dashed line is the warmest training bog).
- Fig 7 caption: "cold bin" was undefined -> "coldest bin".

**Not fixed, for JV:**
1. Fig 2A is the only evidence that the bogs' future climate lies beyond the training raised
   bogs, and the reader could not see the figure (as decided under A2).
2. Section 2 gives the interval but not the point estimate (0.57), and leaves out the warm
   bin's false-positive rate and the "not production skill" caveat, so "expected recall"
   sounds more solid than the Methods allow (as decided under B2/B3).
3. "Most" instead of 86% (as decided under A3).
4. The threshold value (2.16) is only in the caption, and "Tukey upper fence" in Methods is
   jargon (Methods, for M4).

**Second pass:** got a and b right (b only by going back to "Skill against warming" for
0.57). It left c unanswered and said Fig 7B invites "yes", which is the misreading C6
must prevent. No text changed. New points, for JV:
5. **Paragraph 2 repeats** the last sentence of "Skill against warming" ("The skill the map
   can attach to them is the warm bin's"). One of the two could go. Or Reliability could
   keep it and "Skill against warming" stop at the 86%.

> JV: Yes drop the repeat here.

6. "European" in "lies among European non-peat and other-peatland cells" cannot be seen in
   Fig 2A, whose caption does not mark the blocks. The reader inferred it from "Training
   data" (no Norwegian cell warmer than 17.1 °C). Options: drop "European", or say in the
   Fig 2 caption how the blocks are shown.

> JV: Dropping "European" seems the simple solution.

7. "Most" against 86%: the reader also met a 90% (cells, not polygons) in the Methods
   projection-problem section and had to reconcile the two (point 3 again).

  > JV: Maybe thats an argument for keeping "most" --delibertely vague.

8. Question c stays open in the text. Fig 7B shows the warm bin's recall over the lowlands,
   and nothing in the section says that its higher recall is the operating point moving
   (the false-positive rate rises with it; AUC does not). This went to the Discussion
   under B3. Is one clause needed here after all?

> JV: Yes, it would be good to briefly explain that the warm bin's higher recall is due to the operating point moving, and that this comes with a higher false-positive rate. A brief mention in the text would help clarify this for readers. 

> JV: Please consider if we shoudl consolidate to just one paragraph.

**Applied after JV's answers (192 -> 231 words):** "European" dropped (6); "most" kept (7);
one sentence added on why the warm bin's recall is higher (the forest calls raised bog
more readily; false-positive rate 0.36 against 0.05 today), with guards that both rise (8);
the two paragraphs merged into one (JV). Point 5 (repeat of the last sentence of "Skill
against warming") has no answer yet, so both sentences stay. Cutting the one in "Skill
against warming" would save 9 words there.

## JV's direct edits (2026-12-11, commit edfc2fb)

231 -> 221 words. Render clean; every inline value and cross-reference resolves. JV changed
the last sentence: "This recall"; "predicts" for "calls"; the false-positive comparison is
now a parenthesis pointing to @fig-skill, without its numbers; "not because it is more
reliable there" is cut.

**QC points for JV (reported, not changed):**
1. Point 5, "drop the repeat here": which copy? Dropping the Reliability sentence ("The
   recall ... is therefore the warm bin's") leaves "This recall" without its antecedent and
   removes the section's only statement of the interval. Dropping the last sentence of
   "Skill against warming" (9 words) leaves Reliability as is.
2. Cutting "not because it is more reliable there" removes the only explicit answer to
   cold-read question c; the reader must now infer it from the rising false-positive rate.
3. The guard on the false-positive rate still protects "also rises"; its numbers now appear
   only in Discussion (ii) (0.36) and S5 Table.

**Closed (2026-12-11):** QC point 1 resolved by JV: the repeat was dropped from "Skill
against warming" (295 -> 283), Reliability kept as is. Points 2-3: no change.
