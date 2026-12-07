# Alignment brief (shared by all four alignment agents)

Context. A manuscript (ms/ms.qmd) describes an R pipeline (R/RUNALL.R lists the scripts). Six blind readers wrote step-by-step specs:
- review/specdiff/spec_methods.md: written from the methods text ONLY (ms.qmd l. 410-638 and S1/S2 Text l. 870-928). Parameters are tagged {stated|inferred|guessed}. It ends with "Questions I would have to ask the authors".
- review/specdiff/spec_code_B1..B5.md: written from the code ONLY, each for a slice of scripts. Each ends with "Possible defects".

Your job is to compare text and code for YOUR SCOPE (below) and verify every claim against the actual source. The specs are leads, not evidence: open ms/ms.qmd and the R scripts at the cited lines and confirm before you report. Work in the repository at
  C:/Users/julienv/OneDrive - Høgskulen på Vestlandet/Documents/Forskning/Repeat/WP4/DMraisedbog/.claude/worktrees/scratch
(it is at the frozen commit; ms.qmd line numbers there equal those in the specs). The settings registry of the last pipeline run is at
  C:/Users/julienv/OneDrive - Høgskulen på Vestlandet/Documents/Forskning/Repeat/WP4/DMraisedbog/output/pipeline_settings.csv
and pipeline outputs are in the same output/ folder (read-only; you may read small CSVs to check a number, never run pipeline scripts).
Inline R in ms.qmd (`r ...`) reads values from ms/tables/*.csv or the setup chunk (ms.qmd l. 105-400); follow it when a number matters.

DO NOT modify any file in the repository. Write only your output file.

Classify each finding:
- MISMATCH: the text says X, the code does Y.
- UNSTATED-MATERIAL: the code makes a choice that could change results or their interpretation and the text (incl. S1/S2 Text) is silent or ambiguous.
- GUESSED-WRONG: the methods reader guessed and the code did otherwise (only report if consequential).
- TEXT-ONLY: the text describes something the code does not do.
- DEFECT: a code problem (bug, silent row loss, comment≠code with consequences, missing seed) found in the B specs' "Possible defects" or by you, verified in the code.
Do not report UNSTATED-IMMATERIAL items (implementation detail no reader needs).
Severity: R = changes results; I = changes interpretation; W = wording / precision only.
For DEFECTs reported by the B readers that you checked and REJECTED, list them briefly in a separate section with why, so they are not re-investigated.

Write your output to the file named in your scope, as markdown with exactly these sections:

## Findings
A markdown table: | id | class | sev | ms line(s) | code (file:line) | finding (what the text says vs what the code does, concrete values) | suggested fix (ms / code / both, one line) |
Ids: your prefix + number. Sort by severity (R, I, W) then class. Every row must have been checked in the source by you.

## Answers to the methods reader's questions
For each question number in your scope: the answer from the code (one to three lines, with file:line), and whether the ms should say it (yes / S1 Text / no).

## Parameters
A CSV block (```csv) with header:
parameter,ms_line,ms_value,code_value,code_location,registry_script,registry_setting,registry_value,status
One row per numeric or categorical value that the manuscript states in your scope (stated in prose, not inline-R results). status = match | mismatch | not_in_registry | ms_inline (value comes from inline R). registry_* empty if not in the registry.

## Rejected defect claims
Bulleted, brief.

Be precise and terse. Quality over quantity: a smaller list of verified, consequential findings is worth more than a long list of possibilities.
