# Claims the paper argues (step 1 of plan_msShorten.md)

Status (2026-12-11): **draft, for JV to approve or edit.** Worked back from the Discussion
points (i)-(ix) in `ms/ms.qmd` and the Results as they stand on `ms-shorten`.

Each claim is one sentence, with the Results subsection that shows it and the Methods
subsections it needs. A Methods subsection that no claim needs is a candidate for the
Supplement. "Results" and "Methods" columns use the current headings, abbreviated.

**JV:** write `ok`, an edit, or `drop` in the JV column. Add a claim if one is missing.

| # | Claim (one sentence) | Results | Methods it needs | Discussion | JV |
|---|---|---|---|---|---|
| C1 | Under SSP3-7.0, almost all of Norway's mapped raised bogs move into summers warmer than any raised bog in the pooled training data, and the model takes nearly all of them out of the raised-bog class. | Where the future takes...; Projected change | Occurrence data (NO, EU); Three classes; Labels...; Predictors; The model; Projection | (iii), (v) | |
| C2 | The lost raised bogs are predicted to leave peat-forming climate altogether (non-peat), not to become another kind of mire. | Projected change | Why three classes; Labels... (both blocks built the same way) | (i) | |
| C3 | Without any model, raised bogs are rarer in Europe's wet, warm (> 18 °C) climates than in the adjacent band, but this is the weakest line: it rests on very few cells, from a few regions, under a presence rule that left out large warm sites. | Where the future takes... | Model-free description; Labels... (absence draw, which the design weights undo); Europe | (i), (iv), (vii) | |
| C4 | Under SSP3-7.0, today's raised bogs have not lived through their future climate in at least 8 ka by either palaeoclimate record; under SSP1-2.6 the answer depends on how old the bogs are. | The future against the bogs' own past | Climate history | (viii), (ix) | |
| C5 | The projected loss is not an artefact of a model that defaults to "absent" outside its training range: when warm data are held out, the forest calls *more* cells raised bog, and ranks raised bogs about as well as in cooler climates. | Cross-validated skill; Skill against warming | Partitions and CV arms; Skill as a function of warming | (ii) | |
| C6 | The projection is well supported by labelled cells of the two other classes but is an extrapolation with respect to raised bogs, and the skill that can be attached to the mapped bogs is the warm bin's, with a wide interval. | Reliability; Skill against warming | Area of applicability; Projection and reliability mapping; Skill as a function of warming | (ii) | |
| C7 | Under SSP1-2.6, persistence of raised-bog climate is a range set by the loss criterion (about a fifth of the polygons keep the class, practically none keep a typical bog's score), and the bogs that keep the class are the coolest ones. | A milder scenario | Projection (the two loss criteria, OOB reference forest); Which raised bogs persist | (v), (viii) | |
| C8 | The map shows raised-bog-like climate, not raised bog: in the survey footprint it predicts about 100 times the mapped area. | Projected change | Projection (OOB scores in the footprint) | (v) | |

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
2. C3 and C4 together are the "three lines of evidence" argument (Discussion i). Should that
   be stated as its own claim (C0: three lines that fail in different ways agree), with C1,
   C3 and C4 as its parts? It would make the structure option "one shared Methods subsection
   for the two model-free lines" easier to decide.
