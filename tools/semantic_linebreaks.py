"""Reflow the prose of a Quarto/Markdown file to one sentence per line.

Usage: python tools/semantic_linebreaks.py ms/ms.qmd   (rewrites the file in place)

Only prose paragraphs, list items and figure captions are touched. Left as they are:
the YAML header, fenced code chunks (and their #| options), HTML comments, headings,
fenced-div markers (:::), pipe tables and blank lines. A sentence is never split inside
inline code (`r ...`), inside a citation or link bracket, inside parentheses, or after a
common abbreviation (e.g., i.e., et al., Fig., ...). Splitting only removes or adds line
breaks between words, so the rendered document is unchanged.
"""

import re
import sys

ABBREV = {"e.g", "i.e", "et al", "al", "cf", "vs", "fig", "figs", "approx", "ca", "c",
          "eq", "no", "st", "dr", "resp", "incl", "etc", "pp", "vol", "ed", "eds"}
CLOSERS = set(")]*_\"'’”")
LIST_RE = re.compile(r"^(\s*)([-*+]|\d+\.)(\s+)")


def sentence_start(text, k):
    """Does a new sentence plausibly start at text[k]?"""
    c = text[k] if k < len(text) else ""
    if c.isupper() or c == "`" or c == "@":
        return True
    if c in "*_\"“" and k + 1 < len(text):
        return sentence_start(text, k + 1)
    if re.match(r"\([A-Z]\)", text[k:k + 3]):  # figure panel label "(A) ..."
        return True
    return False


def split_sentences(text):
    out, start = [], 0
    in_code = False
    stack = []  # open brackets: "(", "[", or "![" (image caption: splitting allowed)
    i, n = 0, len(text)
    while i < n:
        c = text[i]
        if c == "`":
            in_code = not in_code
        elif not in_code:
            if c == "[":
                stack.append("![" if i > 0 and text[i - 1] == "!" else "[")
            elif c == "(":
                stack.append("(")
            elif c in ")]" and stack:
                stack.pop()
            elif c in ".?!" and all(s == "![" for s in stack):
                word = re.search(r"([A-Za-z][A-Za-z.]*(?: al)?)$", text[start:i])
                if word and (word.group(1).lower() in ABBREV or len(word.group(1)) == 1):
                    i += 1
                    continue
                j = i + 1
                while j < n and text[j] in CLOSERS and text[j] not in "([":
                    if text[j] in ")]":
                        if not stack or stack[-1] == "![":  # closes the caption: no split
                            break
                        stack.pop()
                    j += 1
                if j < n and text[j] == " ":
                    k = j
                    while k < n and text[k] == " ":
                        k += 1
                    # a run-in heading (*Norway.*) or caption title (![**Study area.**)
                    # stays on the line of the sentence it introduces
                    run_in = re.fullmatch(r"(!\[)?(\*\*?|_)[^*_]+\2", text[start:j])
                    if sentence_start(text, k) and not run_in:
                        out.append(text[start:j])
                        start = k
                        i = k
                        continue
        i += 1
    out.append(text[start:])
    return [s.strip() for s in out if s.strip()]


def flush(block, out):
    """block: list of raw lines forming one paragraph or one list item."""
    if not block:
        return
    first = block[0]
    m = LIST_RE.match(first)
    if m:
        indent = " " * len(m.group(0))
        head = m.group(0)
        body = first[len(head):]
    else:
        indent = re.match(r"^\s*", first).group(0)
        head = indent
        body = first[len(indent):]
    text = " ".join([body.strip()] + [b.strip() for b in block[1:]])
    sents = split_sentences(text)
    out.append(head + sents[0])
    out.extend(indent + s for s in sents[1:])


def reflow(lines):
    out, block = [], []
    in_yaml = in_code = in_comment = False
    for idx, line in enumerate(lines):
        s = line.strip()
        if idx == 0 and s == "---":
            in_yaml = True
            out.append(line)
            continue
        if in_yaml:
            out.append(line)
            if s == "---":
                in_yaml = False
            continue
        if in_code or in_comment:
            out.append(line)
            if in_code and s.startswith("```"):
                in_code = False
            if in_comment and "-->" in line:
                in_comment = False
            continue
        verbatim = (
            s == "" or s.startswith("```") or s.startswith("#") or s.startswith(":::")
            or s.startswith("|") or s.startswith("<!--")
        )
        if verbatim:
            flush(block, out)
            block = []
            out.append(line)
            if s.startswith("```"):
                in_code = True
            if s.startswith("<!--") and "-->" not in line:
                in_comment = True
            continue
        if LIST_RE.match(line):
            flush(block, out)
            block = [line]
            continue
        block.append(line)
    flush(block, out)
    return out


if __name__ == "__main__":
    path = sys.argv[1]
    with open(path, encoding="utf-8", newline="") as f:
        lines = f.read().split("\n")
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("\n".join(reflow(lines)))
