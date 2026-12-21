// Included in the header of ms.qmd and supplement.qmd (Typst output only).
// GCB initial submission: lines numbered (double spacing is `linestretch` in the YAML).
#set par.line(numbering: "1")
// Captions left-aligned, so the last line of a long caption does not sit centred.
#show figure.caption: set align(left)
// Paragraph gap, so paragraphs stay apart under double spacing.
#set par(spacing: 2.4em)
// Tables: single-spaced, left-aligned, smaller, without line numbers.
#show table: set par(justify: false, leading: 0.5em, spacing: 0.8em)
#show table: set par.line(numbering: none)
#show table: set text(size: 9pt)
