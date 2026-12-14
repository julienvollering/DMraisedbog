# Ledger: Results, "Skill against warming beyond the training bogs" (R5)

Status (2026-12-14): **in progress.** Under budget (186 words on the corrected count,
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
