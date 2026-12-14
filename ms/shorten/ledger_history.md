# Decision table: Results, "The future against the bogs' own past"

Status (2026-12-14): **for JV to decide (default ok).** 383 words, budget 330 (a guide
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
