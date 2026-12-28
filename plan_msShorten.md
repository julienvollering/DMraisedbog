# Plan: shorten Methods and Results and make them readable

Status (2026-12-28): **every section is rewritten: Methods 3,437 + Results 1,721 = 5,158 against 5,300, 142 under
(952 over this morning). No closed section has to be reopened.** Branch `ms-shorten` (new, from `main`), scratch
worktree. Counts per section and JV's budget decisions are in section 3.
JV has read M14 and Figure 1; "RF" replaces "forest" for the model throughout.
**Now: whole-manuscript pass, started 2026-12-28 (JV approved the outside reader and the full figure run).**
- [x] Outside reader on the full Methods and Results (first outside read of M11, M12 and M14)
- [x] Full run of `ms/make_figures.R`: reproduces every committed table and manuscript figure exactly
- [x] Audit checks (keys, pointers, citations, terms, versions), both renders: clean
- [x] Clear errors fixed; decisions in `ms/shorten/ledger_finalpass.md`
- [x] JV's decisions applied, rendered, recounted
- [x] Claim C5 rewritten (JV): the projected loss rests on the warm absences in training; the production RF's rates are in the note to S5 Table
**Finished and merged into `main` 2026-12-28 (at JV's request); branch `ms-shorten` deleted.**

Earlier status (2026-12-17 to 2026-12-21): **pilot closed (570 -> 355 words, budget 250); budget rule decided
(option A, section 0). Results: decision table for "A milder scenario" (536 against 250)
decided (`ms/shorten/ledger_milder.md`), rewritten, two outside-reader passes, JV cold read
and closed (536 -> 267); denominators unified across Results (563 mapped polygons in the projection domain). "Reliability of the projection where it is read" closed (266 -> 221; `ms/shorten/ledger_reliability.md`). "Where the future takes today's raised bogs, and what is observed there" closed (405 -> 363; `ms/shorten/ledger_occupancy.md`; Fig 2 redrawn). "The future against the bogs' own past" closed (231 -> 235 on the corrected count; 383 on the old one; `ms/shorten/ledger_history.md`); EPOCH-2 precipitation kept in the documented unit (mm/day), since the plausible alternatives do not change the conclusions. **Word counts before 2026-12-14 overcounted Results:** `tools/ms_wordcount.R` skipped only the first line of a figure caption (fixed in 1031f3b; Results about 490 words too high, Methods unaffected); Results is now about 1,640 against 2,400, and the before -> after numbers recorded for earlier Results sections are on the old count. "Cross-validated skill" (R4) closed (258 -> 217; `ms/shorten/ledger_cvskill.md`). Results is now 1,634 against 2,400. "Skill against warming beyond the training bogs" (R5) closed (186 -> 282; `ms/shorten/ledger_skillwarming.md`). Results is now 1,730 against 2,400. "Projected change at the mapped raised bogs" (R6) closed (253 -> 231; `ms/shorten/ledger_projchange.md`): newly suitable area added, footprint comparison cut to a clause, closing sentence to Discussion (v), Fig 5 C-D redrawn (any-cell rule). Results is now 1,708 against 2,400. "Training data" (R7) closed (97 -> 107; `ms/shorten/ledger_training.md`; Fig 1 redrawn: 563 polygons, A cropped and larger, no points in B, 7.5 x 6 in). **All Results sections are closed: Results 1,718 against 2,400.** Section 4 decided (JV, 2026-12-14): only the schematic figure adopted. "Projection and reliability mapping" (M1) closed (610 -> 457; `ms/shorten/ledger_projmapping.md`); reference-forest details to the S8 Table note, land definition to S1 Text. Methods is now 4,736 against 2,900. "The climate history of today's raised bogs" (M2) closed (605 -> 442 after a third outside-reader round; `ms/shorten/ledger_climatehistory.md`); open for JV, not blocking: the size of the averaging bias (how far a 30-year mean can rise above a centennial or millennial slice mean; neither record resolves it). Methods is now 4,570 against 2,900. "A model-free description of climate occupancy" (M3, retitled by JV) closed (406 -> 276; `ms/shorten/ledger_modelfree.md`). Methods is now 4,440 against 2,900. "Area of applicability" (M4) closed (307 -> 178; `ms/shorten/ledger_aoa.md`); the departures from Meyer to S1 Text, one clause in the body. Methods is now 4,311 against 2,900. M5 (Europe: raised-bog records, 357 words, budget 200): rewritten and through two outside-reader rounds (357 -> 348; `ms/shorten/ledger_europe.md`); S2 Fig added (7110 sites over the mire regions). **Then JV decided to restructure the whole training-data block (Norway, Europe, Why three classes, Labels): see section 4a.** **Training block closed (JV, 2026-12-18): 1,125 -> 959** (`ms/shorten/ledger_trainingblock.md`; final outside read's points not taken up, listed there). Methods is now 4,160 against 2,900. 4a done (2026-12-18): step 6 sweep found "non-bog" in four places plus the Fig 4 image, and "defaults to absence" in the prediction sense (A1-A7 in `ledger_trainingblock.md`; JV: A1-A5 to "absence", Fig 4 redrawn; A6-A7 kept); step 8 moved budget.csv and the tables to the new headings. "Software" (M6) closed (190 -> 27; `ms/shorten/ledger_software.md`): package list to a main-text table (@tbl-software), citations filled in by JV. Counter fixed 2026-12-18: multi-line HTML comments were counted (Predictors 283 -> 266). Methods is now 3,980 against 2,900. "Predictors" (M7) closed (266 -> 268; `ms/shorten/ledger_predictors.md`): GCM justified, collinearity sentence (JV), why terrain and palaeoclimate; S1 Table now has a chunk, but the PLOS PDF drops every Supplement table. **Rendering (JV, 2026-12-18): Typst, not LaTeX or the PLOS template; Supplement in its own file. Done on branch `ms-typst`:** `ms/supplement.qmd` (S1-S9 Table, S1-S2 Text, S1-S2 Fig), shared `ms/_setup.R`, APA citations (`ms/apa.csl`, the parent of GCB's style), line numbers and double spacing (`ms/_typst_header.typ`), one author per row (`ms/typst-template.typ`), automatic table widths (`ms/table-widths.lua`). The Supplement cites main-text Figure 3 and Table 2 by number, typed by hand. Methods is now 3,982 against 2,900. **M9 + M10 together (JV, 2026-12-21; 296 + 262 = 558 against 400): decided by JV, rewritten, outside reader twice (558 -> 545; `ms/shorten/ledger_cvarms.md`). JV's edits committed (95e136f); metrics made consistent (f0d724f). **Paused 2026-12-21: the skill curves pool metrics across forests (`plan_skillRevision.md`); M9/M10, R1, R5 resume after its stage 6.** Found: the offset bins hold equal numbers of raised-bog *scores*, not cells (932 = 1,864 x 4 forests / 8), also in the @fig-skill caption and S5 Table; every bin is scored by exactly four forests; S2 Table still has no chunk. **For M10 also:** say the skill curves are recall, false-positive rate and AUC per bin (M1's outside reader did not know). **For M10 (Methods):** say why each offset bin is scored by only some of the five forests (a forest never scores its own partition, so the warmest-partition forest is missing from the warm bin). **For M9:** "five equal groups of 373" cannot hold for 1,864 cells (373 or 372). A new session should read
this plan, `ms/shorten/claims.md` and the calibration notes at the end of
`ms/shorten/ledger_labels.md` first.**
Branch `ms-shorten`, scratch worktree.

## 0. Goal and targets

Target journals (Global Change Biology and similar) allow about 8,000 words of body text
(IMRD, captions excluded). Methods + Results alone are about 7,600 now, so they must shrink to
make room for the Introduction and Discussion. The same work should make Methods and Results
readable for ecologists who are not machine-learning specialists.

**Budget (JV, 2026-12-11; adjust as we go):** Introduction 900, Discussion 1,800, leaving
**Methods + Results 5,300**, proposed as Methods 2,900 and Results 2,400. Subsection budgets are
in `ms/shorten/budget.csv`. Each part keeps a reserve (Methods 200, Results 350) that its
subsection budgets do not use.

**Budgets after the pilot (JV, 2026-12-11): option A.** The Methods total (2,900) and the
Results total (2,400) hold; the subsection budgets are guides only. The pilot showed that
making a section readable costs words (275 after cutting, 355 after the reading tests), so
savings come from moving or cutting whole topics (structural options, section 4; text no
claim needs, `ms/shorten/claims.md`), not from tighter sentences. The Methods reserve (200)
is counted against the pilot's overrun (105). Decide the structural options before the
Methods decision tables.

**Count:** `Rscript --vanilla tools/ms_wordcount.R` (from the repository root). It counts
body prose from `# Introduction` to `# Supporting information`, without code chunks, table or
figure captions, HTML comments or citations; each inline R value counts as one word. This is a
relative gauge; the journal's own count may differ a little.

Baseline (2026-12-11, `main` 522f1df): Introduction 70, Methods 5,055, Results 2,524,
Discussion 562; total 8,211. **Nearly all the cutting falls on Methods** (about 2,150 words
over budget); Results are 124 over.

## 1. The reader and the allowed technical terms (JV agreed to try, 2026-12-11)

**Reader:** a peatland or vegetation ecologist who has read SDM papers but has never fitted a
random forest and has not seen this project.

**Allowed technical terms:** a short list of terms allowed in the body, each defined once in plain
words where it first appears. Any other term is rewritten in plain words, moved to the
Supplement, or kept only with JV's explicit approval (it is then added to the list).
Draft list, for JV to edit:

| Term | Status | Plain-words definition (first use) |
|---|---|---|
| random forest | "RF"/"RFs" (JV, 2026-12-28): defined once at first use, in the manuscript and in the Supplement; never "forest" for the model, which is kept for the ecosystem | RF |
| cross-validation | allowed | |
| recall | allowed | |
| extrapolation | allowed | |
| bio10 (warmest-quarter temperature) | allowed | |
| offset from the training bogs | allowed | |
| pairwise / leave-one-partition-out arms | allowed | |
| dissimilarity index (DI), area of applicability | allowed, after definition | |
| design-weighted prevalence | allowed, after definition | |
| AUC | allowed (JV, 2026-12-11; the reader has read SDM papers) | |
| gdd10 | allowed, written out next to it: "growing degree days above 10 °C (gdd10)" | |
| SSP3-7.0, SSP1-2.6 | allowed (JV, 2026-12-18), defined once in Predictors | high-warming pathway (the focus); strong-mitigation pathway |
| argmax, simplex, VIMP | not allowed without explanation, probably Supplement/code only | |

**Abbreviations (JV, 2026-12-11):** keep the spelled-out name close to its abbreviation:
write it out where the abbreviation is used in a section, not only at its first use in the
paper.

**No conditionals in inline values (JV, 2026-12-11):** the text states a fixed word or
number (e.g. "none"), and a guard in the setup chunk stops the render if the data no longer
support it. `r if (...) "none" else ...` makes the text indeterminate.

## 2. Placement rules: body, Supplement, or code only

- **Body:** the reader needs it to understand or trust a claim in the Results or Discussion,
  or a reviewer would ask about it on the first read. Usually the *what* and *why* of a choice.
- **Supplement:** needed to reproduce the work or to answer a specialist reviewer. Usually the
  *how*: thresholds, weighting formulas, extra cross-validation variants, the second
  palaeoclimate record, sensitivity sweeps.
- **Code only:** implementation details (seeds, tree counts, package arguments, file names).
  Cut from the manuscript only after confirming that code comments, the registry or
  `notebook.md` record them.

A body sentence may point to the Supplement in one clause ("thresholds in S1 Text").
Reasons for a choice are given once, in Methods; Results do not repeat them.

## 3. Workflow

1. **List the claims, working back from the Discussion.** Draft the 6-8 main findings the
   paper argues, each one sentence, with the Results paragraph and the Methods subsections it
   depends on. JV approves or edits. File: `ms/shorten/claims.md`. Text that supports no claim is
   a candidate for the Supplement.
2. **One decision table per section** (`ms/shorten/ledger_<section>.md`): one row per unit of
   text (a design choice, justification, number or caveat), with the claim it supports, the
   proposed placement and a one-line reason, the technical terms it uses, and an empty **JV**
   column. JV fills in the JV column; that is the main way JV's decisions come in.
   **Default JV: ok (JV, 2026-12-14):** Claude pre-fills every JV cell with "ok"; JV
   overwrites only the rows they disagree with, and the table is then taken as decided.
   **A ledger holds decisions, never text** (JV, 2026-12-11): no proposed wording and no copy
   of text moved to the Supplement, because both go stale as soon as `ms/ms.qmd` changes. The
   text lives only in `ms/ms.qmd`; the ledger records departures from its decisions and points
   to the diff.
3. **Rewrite** the section following those decisions, directly in `ms/ms.qmd`. Text bound for the Supplement is moved
   verbatim first and edited later, so nothing is lost. Inline `S()` values and cross-references
   stay intact.
4. **Test readability, twice:**
   - *Outside reader first:* a reviewer agent playing the reader, with no access to the code,
     writes a one-line summary of each paragraph and flags where it got lost (as in the
     2026-12-06 spec-diff review).
   - *Cold read by JV (optional from 2026-12-14; JV may skip it, but the 2-3 questions are
     still written into the decision table):* JV reads the rendered section and answers 2-3 questions set in the
     decision table ("Why three classes?", "What does the offset axis measure?"). An answer that
     misses what the text intends counts as a failure. Wording is then reviewed in
     `git diff --word-diff`.
   - *Rerun the outside reader after fixing what it flagged*, before JV's cold read: in the
     pilot, the first round of fixes left the misreading JV then made.
5. **JV's direct edits** (JV, 2026-12-11). Once the reading tests are through, JV edits the
   section in `ms/ms.qmd` directly: style, wording, minor tweaks. Claude does not touch the
   section while JV edits. When JV says it is done, Claude commits the edits on their own
   ("JV's edits: <section>") so they stay separable from Claude's, then recounts, renders
   and checks that every inline value and cross-reference still resolves. Claude does not
   reword JV's edits; a problem it finds (a broken value, a reintroduced term not on the
   list) is reported to JV, not fixed silently.
6. **Close the section** with a commit giving words before -> after, and update the progress
   table. Only then move to the next section.

**Order:** claims -> pilot -> Results sections -> Methods sections -> Supplement rewrite ->
whole-manuscript pass (word count, outside reader again, render check of every `S()` and
cross-reference). Results go before Methods because the trimmed Results show which Methods
are needed.

**Pilot:** "Labels, land-use screen and absence draw" (570 words, budget 250), the most
technical section. It calibrates how aggressive the cuts are and refines the placement rules
before the rest.

**Section order (proposed 2026-12-11, for JV to edit).** Within each part, sections go in
order of words over budget, largest first, as counted by `tools/ms_wordcount.R` on
2026-12-11 (Methods 4,865 against 2,900; Results 2,257 against 2,400). Departures from that
order are noted in the table. Recount before each new section; if the order changes much,
update this table.

| # | Section (current heading) | Start | Now | Budget | Over now | Note |
|---|---|---|---|---|---|---|
| | **Results** | 2,257 | **1,742** | **2,070** | **-328** | Subsection budgets add up to 2,100: no reserve left |
| R1 | Reliability of the projection where it is read | 266 | 134 | 200 | -66 | Done (221); 134 after the skill revision |
| R2 | Where the future takes today's raised bogs, and what is observed there | 405 | 264 | 350 | -86 | Done (363 on the old count) |
| R3 | The future against the bogs' own past | 383 | 270 | 330 | -60 | Done (235, corrected count); +35 on 2026-12-28 (the SSP1-2.6 precedent is thin) |
| R4 | Cross-validated skill | 258 | 119 | 220 | -101 | Done (217); on 2026-12-28 the training size of the folds corrected, and the paragraph on cells warmer than any raised bog cut, because R5 says it better (JV) |
| R5 | Skill along the temperature gradient (was: Skill against warming beyond the training bogs) | 295 | 321 | 300 | 21 | Done (282); rewritten in the skill revision, with JV's edits; the SSP1-2.6 test reworded 2026-12-28 |
| R6 | Projected change at the mapped raised bogs | 265 | 231 | 280 | -49 | Done (231) |
| R7 | Training data | 97 | 107 | 120 | -13 | Done (107) |
| R8 | A milder scenario | 536 | 296 | 300 | -4 | Done (267 on the old count, 202 on this one); then +302 for restoration and protection, cut to 92 on 2026-12-28 (`ledger_restoration.md`, JV decided) |
| | **Methods** | 4,865 | **3,411** | **3,230** | **181** | Subsection budgets add up to 2,750, reserve 480 |
| M1 | Projection (was: Projection and reliability mapping) | 610 | 382 | 250 | 132 | Done (457); 382 after the skill revision |
| M2 | The climate history of today's raised bogs | 605 | 442 | 300 | 142 | Done (442) |
| M3 | A model-free description of climate occupancy | 406 | 276 | 200 | 76 | Done (276) |
| M4 | Area of applicability | 307 | 148 | 120 | 28 | Done (178); 148 after the skill revision |
| M5 | Europe block | 357 | 357 | 200 | 157 | Done in the training block (4a) |
| M6 | Software | 190 | 27 | 50 | -23 | Done (27) |
| M7 | Predictors | 283 | 279 | 150 | 129 | Done (268); +11 on 2026-12-22 (palaeoclimate sampling) |
| M8 | Norway block | 303 | 222 | 200 | 22 | Done in the training block (4a) |
| M9 | Partitions and cross-validation arms | 296 | 241 | 200 | 41 | Rewritten with M10 (300 -> 254, `ledger_skillgradient.md`, JV decided; the metric definitions are back). Outside read once. JV read and edited; closed |
| M10 | Skill along the temperature gradient (was: Skill as a function of warming beyond the training bogs) | 262 | 144 | 200 | -56 | Rewritten with M9 (273 -> 144). Outside read once; closed |
| M11 | Which raised bogs persist under the milder scenario | 138 | 87 | 80 | 7 | Rewritten with M12 (`ledger_model.md`, applied as drafted). JV read and edited; closed without an outside read |
| M12 | The model | 204 | 109 | 150 | -41 | As M11 |
| M13 | Three classes | 120 | 188 | 100 | 88 | Done in the training block (4a) |
| M14 | Study system, question and design | 453 | 248 | 250 | -2 | Rewritten around the design figure (504 -> 248; `ledger_studysystem.md`, JV decided); read by JV, reason for bio10 rewritten. No outside read yet |
| M15 | Restoration and protection of the mapped raised bogs | 246 | 71 | 50 | 21 | Rewritten (246 -> 71), the rest in S3 Text; JV decided (`ledger_restoration.md`). Outside read once; closed |
| pilot | Land-use screen and climate-stratified draw (both blocks) | 570 | 193 | 250 | -57 | Done in the training block (4a) |

"Start" is the count when the section order was set (2026-12-11; the pilot and R8 from the progress
table, section 5), partly on the old counting rules. "Now" is `tools/ms_wordcount.R` on `ms-shorten`
after the rewrite of M14 (2026-12-28); budgets as decided below.

**After M14 (2026-12-28): Methods 3,411 + Results 1,742 = 5,153 against 5,300, 147 under.** Every section is
rewritten and no closed section has to be reopened. The 147 words are the margin for the whole-manuscript pass.

**After JV's read and edits (2026-12-28):** Methods 3,670 + Results 1,742 = **5,412 against 5,300, 112 over**.
Only M14 is left (504 words, guide 250). It closes the gap if it ends at about 390 words or fewer, so no closed
section has to be reopened unless M14 fails to shrink.

**After M11 + M12 (2026-12-28):** Methods 3,704 + Results 1,871 = **5,575 against 5,300, 275 over**.
Only M14 is left (504 words, guide 250): at its guide the total is about 5,321, so one closed section will probably
have to be reopened, first the Europe block (157 over its guide).

**After M9 + M10 (2026-12-28):** Methods 3,790 + Results 1,858 = **5,648 against 5,300, 348
over** (5,613 before the outside read).
Left to do: M11, M12 and M14, 849 words against guides of 480. If they meet their guides the total is
about 5,279, just inside the budget, before what the reading tests add.

**After the restoration cut (2026-12-28):** Methods 3,999 + Results 1,850 = **5,849 against 5,300, 549
over** (was 952). The open sections (M9-M12, M14) are 542 over their guides, so meeting every guide
would bring the total to about 5,307.

**Budget check (2026-12-28, on `main` at 38ffea0, before the cut and the new split).**

| Part | Now | Budget | Over |
|---|---|---|---|
| Methods | 4,182 | 2,900 | 1,282 |
| Results | 2,070 | 2,400 | -330 |
| **Methods + Results** | **6,252** | **5,300** | **952** |
| Introduction (notes, not drafted; 381 on `ms-introduction`) | 70 | 900 | |
| Discussion (notes, not drafted) | 885 | 1,800 | |
| Body, with Introduction and Discussion at budget | 8,952 | 8,000 | 952 |

- **The open sections cannot close the gap alone.** The closed Methods sections hold 2,514 words,
  which leaves 386 of the 2,900 for the open ones (M9-M12 and M14: 1,422; M15: 246). With M9-M12
  and M14 all cut to their guides (880), Methods + Results would be 5,710, still 410 over. That is optimistic:
  the closed Methods sections ended 38% over their guides.
- **Restoration and protection is the largest unbudgeted item:** 548 words (M15 246, R8 302), and no
  claim in `claims.md` depends on it.
- **Decided (JV, 2026-12-28):**
  - (a) **Restoration and protection: about 150 words in the body** (Methods about 50, Results about
    100), the rest to the Supplement. With this and the open sections at their guides, Methods +
    Results would be about 5,310.
  - (b) **Methods may use the 330 words Results does not need.** The 5,300 total holds; the split becomes
    Methods 3,230, Results 2,070 (`budget.csv`; no reserve left in Results).
  - (c) **If still over after the open sections, reopen the closed sections furthest over** (Europe
    block, M2, M1, M7). The total is not raised. Look at the count first.

Done: Labels, land-use screen and absence draw (pilot); A milder scenario (Results); Reliability (Results); Where the future takes today's raised bogs (Results); The future against the bogs' own past (Results); Cross-validated skill (Results); Skill against warming (Results); Projected change (Results); Training data (Results); Projection and reliability mapping (Methods, M1); The climate history of today's raised bogs (Methods, M2); A model-free description of climate occupancy (Methods, M3); Area of applicability (Methods, M4); Training data: three classes in two blocks (Methods, M5 + M8 + M13 + pilot, restructured); Software (Methods, M6); Predictors (Methods, M7).

## 4. Structural options (decide early; they save more than line edits)

**Decided (JV, 2026-12-14): yes to the schematic figure only; no to the other four.**
Software stays in the body (to be cut in place, M6); reasons are not policed into Methods
only; the milder scenario stays as closed in Results; the two model-free lines keep
their own Methods subsections (M2 and M3 separately).

- [x] A method schematic figure (data blocks -> three classes -> bio10 partitions -> offset
      skill curve -> projection) replacing much of "Study system, question and design" and
      its list of five design decisions.
- [ ] Reasons for each choice in Methods only; Results report findings.
- [ ] Software (190 words) mostly to the Supplement.
- [ ] Milder scenario (Results, 536 words): numbers to S6 Table, two sentences of findings in
      the body.
- [ ] Two model-free lines (occupancy, climate history): consider one shared Methods
      subsection.

## 4a. Restructure of the training-data block (JV, 2026-12-17)

**Why.** While editing M5, JV questioned the order of Methods from *Raised-bog occurrence
data* to the end of *Labels, land-use screen and absence draw*: terms are used before they
are defined ("all three classes", "absence candidate" before *Why three classes*); the
occurrence sections are not about presences only (Norway's complete survey is what makes
its absences informative); and each block's logic (where bog cells come from, where the
other two classes may come from, what labels them) is split over three subsections held
together by cross-references.

**Decided (JV, 2026-12-17):** reorganise as three classes first, then one subsection per
block, then what both blocks share. Headings are placeholders:

```
## Training data (or: Three classes in two blocks)
### Three classes         - why three; defines "absence" once (below)
### Norway block          - inventory -> bog cells; survey footprint -> where absences come from; AR50 labels them
### Europe block          - Natura 2000 (+ plots) -> bog cells; region IV x EU-27 domain + mask -> absences; EPM labels them
### Land-use screen and climate-stratified draw (both blocks)
```

**"Absence"** (proposed, JV to confirm in the ledger): defined once, in *Three classes*,
as a cell of either of the other two classes (an absence of raised bog, its class read from
a land-resource map); where only one class is meant, name it. Not "background" (means
unlabelled in presence-background SDMs) and not "non-bog" (too close to "non-peat").

**Steps** (one commit each; tick when done):
- [x] 1. JV's partial M5 edits committed on their own (a106672).
- [x] 2. **Verbatim move** into the new outline: text only moved, so the diff shows nothing
      lost. Old M5 and the pilot section ("Labels, land-use screen and absence draw") and
      "Why three classes" (M13) are dissolved into the new block.
- [x] 3. **Join-up pass**: remove cross-references and duplicates ("(below)", "next
      section", the buffer "same as in the European block", the mask's reason twice), add
      the definition of "absence", fix *Study system*'s pointer ("this section and the next
      three").
- [x] 4. **Decision table** (JV decided: T1 citations, T4 question answered with one sentence) `ms/shorten/ledger_trainingblock.md` for the merged block
      (default ok); the pilot (`ledger_labels.md`), M5 (`ledger_europe.md`) and M13 point
      to it. Carry over M5's open points (climate-data extent, 1 km^2^ threshold, plot bias,
      plot precision) and the Joosten/Atlantic-bog note.
- [x] 5. Rewrite per the table (b4207ac, 1,132 -> 1,020); outside reader twice (1,020 -> 1,087 -> 1,103). **Waiting for JV's edits** (step 7), then step 6 (the "absence" sweep).
- [x] 6. **"Absence" sweep** outside the block: model-free section (design weights), Table 1
      and Fig 1, Fig 2 captions ("European absence domain"), S1 Text, S design-weighting
      note. Reported to JV as a list, not rewritten silently. Done 2026-12-18: A1-A7 in
      `ledger_trainingblock.md`, waiting for JV.
- [x] 7. JV's edits; closed 2026-12-18 (1,125 -> 959); close with words before -> after (before: Norway 303 + Europe 350 +
      Why three classes 120 + Labels 352 = 1,125; budgets 200 + 200 + 100 + 250 = 750).
- [x] 8. Update budget.csv, section order table and progress table to the new headings.
      Done 2026-12-18: budget.csv rows renamed, guide budgets kept (100, 200, 200, 250).

**Progress notes** (newest on top):
- 2026-12-18: steps 6 and 8 done. Sweep: "non-bog" in M10 (l. 809), R4 (l. 949), the @tbl-cv caption, the Fig 4 caption and the Fig 4 image; "defaults to absence" (R4, prediction sense); "absence domain" in the Fig 1 caption; everything else consistent. Nothing rewritten. Block subsections now count 188 + 222 + 356 + 193 = 959 against guides 100 + 200 + 200 + 250. The render after f9bef0c has not been rerun (leave it to the whole-manuscript pass).
- 2026-12-18: step 7: JV's edits committed (a4d623c, 161238f); block 1,103 -> 967 (Three classes 188, Norway 227, Europe 354, shared 198). Render: one warning, `[@...; @s2-fig]` is read as a citation (S2 Fig not linked). Final outside read: 5 points, reported to JV (`ledger_trainingblock.md`). Not closed until JV answers them.
- 2026-12-17: step 4 drafted (`ledger_trainingblock.md`, about 1,030 expected after the cut). Checked: neither the climate-data extent nor the European Peatland Map coverage removes any area from region IV x EU-27 (495,223 km^2^ either way), so both limits can go (row E7). Waiting for JV's decisions; then step 5.
- 2026-12-17: step 3 done: absence defined in *Three classes*, with the block structure in one sentence; grid sentence moved up; "(below)" and "same as in the European block" gone; European domain and its map joined; "Both blocks ... screened" cut; Study system pointer "next two". Words: 196 + 327 + 409 + 200 = 1,132 (+19: the structure sentence). Render clean.
- 2026-12-17: step 2 done (verbatim; the check compared sorted non-heading lines). Block words after the move: Three classes 120, Norway 360, Europe 424, shared 209 = 1,113 (the 1,125 above predates JV's M5 edit).
- 2026-12-17: subplan written; steps 1 done. S2 Fig legend follows JV's "northern fen"
  for region III (a089378).

## 5. Progress

| Section | Before | Budget | After | Decision table | Outside reader | JV cold read | JV edits |
|---|---|---|---|---|---|---|---|
| Claims list | - | - | - | `claims.md` (JV approved) | | | |
| Labels, land-use screen and absence draw (pilot) | 570 | 250 | 355 | `ledger_labels.md` (JV decided) | done, 6 fixes | done: 1 pass, 1 different reason (adopted), 1 fail (fixed) | done |
| A milder scenario (Results) | 536 | 250 | 267 | `ledger_milder.md` (JV decided) | done twice, 8 + 4 fixes; 5 open, resolved | done: 3 pass | done, two rounds (323 -> 267); closed |
| Reliability of the projection where it is read (Results) | 266 | 200 | 221 | `ledger_reliability.md` (JV decided) | done twice, 3 fixes; 8 open, resolved | not answered (JV closed after edits) | done (231 -> 221); closed |
| Where the future takes today's raised bogs (Results) | 405 | 350 | 363 | `ledger_occupancy.md` (JV decided; default ok) | done once, 7 fixes; 3 open, resolved | 2 of 3 answered (pass) | done, two rounds; closed. Fig 2 redrawn (B Europe only, new C, A follows the Norwegian bogs); Table 2 to S4 Table |
| The future against the bogs' own past (Results) | 231 (383 on the old count) | 330 | 235 | `ledger_history.md` (JV decided; default ok) | done twice, 6 + 5 fixes; open points resolved | not answered (JV closed after edits) | done; closed. Fig 3B bracket at 6 ka, 'bog pixels', labels lowered. EPOCH-2 units: kept as documented |
| Cross-validated skill (Results) | 258 | 220 | 217 | `ledger_cvskill.md` (JV decided; all ok) | done twice, 7 + 5 fixes; 7 open, not taken up | not answered (JV closed after corrections) | JV's corrections to the warm-tail sentence (three rounds); closed |
| Skill against warming (Results) | 186 | 300 | 282 | none (under budget); `ledger_skillwarming.md` lists the known fixes; JV's notes applied | done twice, 6 + 2 fixes; once more on the new opening | not answered (JV closed after edits) | done; closed |
| Projected change at the mapped raised bogs (Results) | 253 | 280 | 231 | none (under budget); `ledger_projchange.md` lists the known fixes | done twice, 7 + 3 fixes; 7 open, not taken up | not answered (JV closed after edits) | done, three rounds; closed. Newly suitable area; footprint test cut to a clause; Fig 5 C-D any-cell rule |
| Projection and reliability mapping (Methods, M1) | 610 | 250 | 457 | `ledger_projmapping.md` (JV decided; all ok) | done twice, 7 + 3 fixes; 2 open, one carried to M10 | not answered (JV closed after edits) | done; footprint sentence split after; closed |
| The climate history of today's raised bogs (Methods, M2) | 605 | 300 | 442 | `ledger_climatehistory.md` (JV decided; all ok) | three times, 6 + 2 fixes (round 3 after JV's edits); open: size of the averaging bias (JV's note) | not answered (JV closed after edits) | done; closed |
| A model-free description of climate occupancy (Methods, M3) | 406 | 200 | 276 | `ledger_modelfree.md` (JV decided; all ok, new title) | done twice, 6 + 3 fixes; 2 proposed to JV, not taken up | not answered (JV closed after edits) | done; closed |
| Area of applicability (Methods, M4) | 307 | 120 | 178 | `ledger_aoa.md` (JV decided; A4 to S) | done twice, 7 + 5 fixes; 5 open, not taken up | not answered (JV closed after edits) | done; paragraph 2 to S1 Text; closed |
| Europe: raised-bog records (Methods, M5) | 357 | 200 | 348 | `ledger_europe.md` (JV decided; E2 hint, E9 and E14 cut) | done twice, 9 + 5 fixes; 6 open, for JV | | |
| Training data (Results) | 97 | 120 | 107 | none (under budget); `ledger_training.md` lists the known fixes | done twice, 4 + 3 fixes; 5 open, resolved | not answered (JV closed after Fig 1) | none; closed. Fig 1: 563 polygons, A cropped and larger, no points in B, 7.5 x 6 in |
| Training data: three classes in two blocks (Methods; M5 + M8 + M13 + pilot) | 1,125 | 750 (guide) | 959 | `ledger_trainingblock.md` (JV decided; default ok) | three times: 2 rounds (fixes), final read 5 points not taken up | not answered (JV closed after edits) | done; closed 2026-12-18. Render warning fixed by JV (f9bef0c) |
| Predictors (Methods, M7) | 266 | 150 | 268 | `ledger_predictors.md` (JV decided; all ok, 4 questions answered) | done twice, 5 + 3 fixes; collinearity taken up by JV | not answered (JV closed after edits) | done; closed |
| Software (Methods, M6) | 190 | 50 | 27 | `ledger_software.md` (JV decided; list to a main-text table) | skipped (JV) | not answered (JV closed after edits) | done (citations filled in); closed |
| Partitions and CV arms + Skill as a function of warming (Methods, M9 + M10) | 558 | 400 | 545 | `ledger_cvarms.md` (JV decided; P4 short, W12 cut) | done twice, 9 + 3 fixes; 4 open, for JV | | |
| Restoration and protection (Methods M15 + part of R8) | 548 | about 150 | 163 | `ledger_restoration.md` (JV decided; P6, P11, P14 cut) | once, 2 fixes | | |
| Partitions and CV arms + Skill along the temperature gradient (Methods, M9 + M10, after the skill revision) | 573 | 400 | 385 | `ledger_skillgradient.md` (JV decided; metric definitions to the @tbl-cv caption) | once, 5 fixes; open points answered by JV | | |
| The model + Which raised bogs persist (Methods, M12 + M11) | 345 | 230 | 196 | `ledger_model.md` (applied as drafted) | skipped | | done; closed |
| Study system, question and design (Methods, M14) + the design figure | 504 | 250 | 248 | `ledger_studysystem.md` (JV decided) | not yet | | |
