-- Clear pandoc's relative column widths, so Typst sizes table columns to their content.
-- kable's pipe tables get fixed widths from the dash counts of their separator line
-- whenever a row is wider than 72 characters, which crushed the narrow columns.
function Table(t)
  for i, c in ipairs(t.colspecs) do
    t.colspecs[i] = { c[1], pandoc.ColWidthDefault }
  end
  return t
end
