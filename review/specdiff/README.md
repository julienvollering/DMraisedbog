# Spec diff: does ms.qmd describe what the code does?

Plan: `plan_qualityControl.md`, Part A. Frozen at commit 7447c29 (`main`).

## How it was run

- **Methods reader (A)** read only the Materials and methods section (ms.qmd l. 410-638)
  plus S1 Text and S2 Text (l. 870-928), extracted with the original line numbers as a
  left margin.
- **Code readers (B1-B5)** each read only their slice of the RUNALL scripts plus
  `R/config.R` and `R/functions.R`.
- Each reader was a headless session started in its own folder outside the repo:
  `claude -p "<prompt>" --safe-mode --tools Read Write Glob Grep --permission-mode acceptEdits`.
  `--safe-mode` loads no CLAUDE.md, memory, skills or MCP servers, and the file tools are
  confined to the working folder, so the readers saw nothing but their inputs (checked
  with a smoke test before the run, and by each reader's "Files opened" line).
- The prompts are in `prompts/` (the spec format is appended to each).

To rerun: extract the same line ranges from the current ms.qmd, copy the same script
slices, run the six readers, then the alignment.

## Files

- `spec_methods.md`, `spec_code_B1..B5.md`: the raw specs.
- `../specdiff_report.md`: the aligned findings, for triage.
- `../ms_parameters.csv`: the parameters the manuscript states, checked against the
  settings registry, as of this run. No longer read by the audit digest (retired
  2026-12-11: its line numbers and verdicts go stale as ms.qmd is edited).
