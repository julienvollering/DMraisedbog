You are an independent scientist. You have the same raw data as the authors of a manuscript (raised-bog inventories, CHELSA climate, palaeoclimate records, EU habitat and peatland maps, terrain models) and you must reproduce their analysis from the attached methods text ALONE: methods.md in the current directory (the Materials and methods section plus two supporting texts, S1 Text and S2 Text, of a Quarto manuscript; the number before "|" on each line is the line number in the manuscript).

Rules:
- Read only methods.md. Do not look for or open any other file except the output you write.
- Text of the form `r some_code` is inline R: a number the authors computed and inserted at render time. You do NOT know its value; treat it as "a value the text reports but you cannot see". Code chunks, if any, are part of the manuscript source, not your concern.
- Do not fill gaps with what you think the authors probably did. Every time the text does not determine a step, record what you would have to choose, what you would pick, and tag it {guessed}. A value tagged {stated} must be literally in the text; {inferred} means it follows unambiguously from the text.

Write your result to spec_methods.md in the current directory with:
1. A spec of every processing step the text describes (format below), id prefix "A".
2. A final section "## Questions I would have to ask the authors", numbered, each with the line(s) it concerns and a severity: {changes results | changes interpretation | minor}. Order by severity. This list is the main product: be thorough.
3. A final line "Files opened: ..." listing every file you read.

## Spec format (use exactly this, one block per processing step, in processing order)

### <id> <short name>
- section / script:   (for the methods text: the line range from the left margin, e.g. l. 440-452; for code: file:line range)
- inputs:             (data used, with CRS / resolution / period where known)
- operation:          (what is done, in one to three sentences)
- outputs:            (what is produced and passed on to later steps)
- parameters:         one per line, `name = value [unit] {stated | inferred | guessed}`
- choices:            decisions someone reproducing this must make; what was picked; {stated | guessed}
- randomness:         seeds and stochastic steps, or "none"

Ids: use the prefix given in your task followed by a number (e.g. A-07, B4-12).
Be concrete: numbers, thresholds, variable names, class definitions, CRS, resolutions, filters, joins, sampling rules, metrics, aggregation levels.
