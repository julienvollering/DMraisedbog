# Decision table: "Software" (M6)

Status (2026-12-18): **closed (190 -> 27).** Budget 50 (a guide
only). Methods 4,160 -> 3,986 against 2,900 (47 of that is the counter fix, below). Section 4 decided that Software stays in the body and is cut in place.

Placement: **B** body, **S** Supplement, **C** code only, **X** cut (said elsewhere, or
supports nothing in the paper). Claims are those in `claims.md`. No claim needs this section;
it is there because a reviewer and the journal expect the software to be named and cited.
`claims.md` ("Text that supports no claim"): package list and versions to the Supplement;
the body keeps R, randomForestSRC and the repository link.

What the rest of the paper already carries, so this section need not:
- *The model* (M12): randomForestSRC, cited, and "the values and the package version are in
  S1 Text".
- *Predictors* (M7): elevatr for European elevation, cited.
- S1 Text, *Random forest settings*: "randomForestSRC 3.6.2".
- Nowhere: the randomForest/glmnet importance check and the MIAmaxent frequency-of-observed-
  presence plots. No result, table or figure in the manuscript or the Supplement reports
  either, so naming their packages supports nothing a reader can see.

Citations do not count in `tools/ms_wordcount.R`, so every package can stay *cited* in the
body at almost no cost; what costs words is saying what each one did.

**JV:** every cell starts as `ok`; overwrite only the rows you disagree with.

| # | Unit of text (current) | Claim | Proposed | Reason | JV |
|---|---|---|---|---|---|
| W1 | All analyses were run in R [TODO cite R Core Team] | - | B | Expected by every journal | ok |
| W2 | sf and terra for spatial data, cited | - | B, name and citation only; role to S | Roles are *how*; a reader of the body needs to know which software, not which line each served | ok |
| W3 | randomForestSRC for the forest, cited | - | B, name and citation only | Already cited with its role in *The model*; named here so the list is complete | ok |
| W4 | FNN for the nearest-neighbour searches behind the dissimilarity index [TODO cite] | - | B name and citation; role to S1 Text (*Dissimilarity index* paragraph, where the nearest-neighbour distances are) | The dissimilarity index's details are already in S1 Text (M4) | ok |
| W5 | elevatr for European elevation, cited | - | B, name and citation only | Role already in *Predictors* | ok |
| W6 | rnaturalearth for country boundaries [TODO cite] | - | B name and citation; role to S | As W2 | ok |
| W7 | foreign for reading the survey attribute tables | - | C | An import utility, cited by no one; the code records it. Version to the S list with the rest | ok |
| W8 | MASS for kernel bandwidths [TODO cite Venables & Ripley] | - | B name and citation; role to S2 Text (the kernel density sensitivity of the climate history) | Its only use the paper reports is in S2 Text | ok |
| W9 | the tidyverse for data handling [TODO cite Wickham et al. 2019] | - | B, name and citation only | Customary to cite | ok |
| W10 | randomForest, glmnet and MIAmaxent used only in diagnostics: importance check against other learners; frequency-of-observed-presence plots [TODO cite] | - | X | Neither diagnostic is reported anywhere in the paper (see above). Alternative: S, if JV wants the importance check mentioned in S1 Text's *Dissimilarity index* paragraph, which would then need its result | ok |
| W11 | Versions: R 4.6.2; sf 1.1-2, ... MIAmaxent 1.4.1 (+ the HTML comment on where they come from) | - | S, a new *Software* paragraph at the end of S1 Text, with the roles from W2, W4, W6-W8; the comment moves with it | Reproduction detail; the body points to it in one clause | ok |
| W12 | The full pipeline is available at <github URL> | - | B | Reviewers look for it here. Note: a Data Availability Statement (GCB and PLOS both have one) would carry it outside the word count; the manuscript has none yet | ok |
| W13 | TODO(JV): archive a release (Zenodo) and cite it | - | B, TODO kept | Still open | ok |

**Terms not on the allowed list:** none.

**Expected length:** about 30-35 words: one sentence naming R and the eight packages with
citations, pointing to S1 Text for their roles and versions, and the repository sentence.
Within the budget of 50. Saving: about 155 words.

**Outside reader:** proposed to skip it. The section explains nothing; there is no reasoning
for a reader to lose. Cold-read questions: none.

## Questions for JV

1. W10: cut the diagnostic packages, or keep the importance check (S1 Text, with its
   result)?
2. W12: keep the repository sentence in Methods, or open a Data Availability Statement now
   (it would also hold the data sources' licences and the Zenodo DOI)?

## JV's decisions (2026-12-18)

- Outside reader skipped. W10: ok (cut). W12: the repository sentence stays in Methods (code
  is not "data availability"); an empty `# Data availability` heading added after the
  Discussion, to be filled in later.
- **The package list leaves the body as a main-text table (@tbl-software), not as S1 Text**
  (JV: the words would still count for the journal even if citations do not count here,
  and the package citations must stay in the main reference list so the authors get
  credit). Options weighed: a main-text table (chosen: outside the word count, citations
  in the main list, versions in the table); citing each package where it is used (sf,
  terra and the tidyverse have no such place, MASS only in S2 Text); the list in S1 Text
  (credit depends on whether the journal lists SI references; not confirmed for GCB);
  citations alone in one sentence (author-year citations likely count for the journal).
- **Software citations elsewhere removed** (JV: where they do not support a claim with a
  journal article): randomForestSRC in *The model* and elevatr in *Predictors*; both are
  `@software` entries, now cited in the table only. The package names stay in the text.

**Departures when applying it:** W11 went to the table, not to S1 Text, so S1 Text gets no
*Software* paragraph; the versions comment sits under the table. "foreign" left the
comment with W7. R's version moved into the body sentence ("R 4.6.2"), as R has no row.

**Counter (`tools/ms_wordcount.R`), two fixes:** pipe tables and their `: caption` lines
are now skipped like chunk tables; and the HTML-comment rule now spans lines (`(?s)`).
Before, a comment running over several lines was counted as prose: Predictors was 17
words too high (283 -> 266) and the old Software 30. No other section changed.

**Render:** clean for this section (table, its cross-reference and the four citations in
it resolve; four citations are still TODO: FNN, rnaturalearth, MASS, tidyverse, and R
itself). Unrelated: `@fig-natura2000` does not resolve (from f9bef0c: the S2 Fig is in the
Supplement, written as a Quarto cross-reference); the PLOS "Only two paragraph" errors as
before.

## Where the text is

Only in `ms/ms.qmd`; this file holds decisions, not text.

## JV's edits and close (2026-12-18)

JV filled in the five TODO citations (R, FNN, rnaturalearth, MASS, tidyverse; new `.bib`
entries): 33 -> 27, as the R placeholder had counted as words. JV closed without a cold read.
All five keys are in the `.bib`; not re-rendered after this edit.
