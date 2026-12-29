"""Cut a long table of the paper to a summary and write all its rows to a CSV file.

Usage: python3 tools/cut_table.py LABEL KEEP_EXPR CSV TEX [TEX ...]

LABEL is the \\label of the longtable; KEEP_EXPR is a Python expression in
`cells` (the list of cell strings of a row) that is true for the rows to keep.
The CSV is written from the first TEX file; the same rows are removed from the
others (translations), matched by their first cell.
"""
import csv
import re
import sys


def table_span(text, label):
    i = text.index("\\label{%s}" % label)
    a = text.rfind("\\begin{longtable}", 0, i)
    b = text.index("\\end{longtable}", i)
    return a, b


def rows_of(body):
    start = body.index("\\endhead") + len("\\endhead")
    out = []
    for line in body[start:].split("\n"):
        if line.rstrip().endswith("\\\\") and "&" in line:
            out.append(line)
    return out


def cells_of(line):
    return [c.strip() for c in line.rstrip().rstrip("\\").split(" & ")]


def main(label, keep_expr, csv_path, tex_paths):
    keep_first = None
    for n, path in enumerate(tex_paths):
        text = open(path).read()
        a, b = table_span(text, label)
        body = text[a:b]
        rows = rows_of(body)
        if n == 0:
            head = body[: body.index("\\endhead")]
            header = re.findall(r"\\textrm\{(.*?)\}\s*(?:&|\\\\)", head.split("\\toprule")[1])
            with open(csv_path, "w", newline="") as f:
                w = csv.writer(f)
                w.writerow(header)
                for r in rows:
                    w.writerow(cells_of(r))
            keep_first = {cells_of(r)[0] for r in rows if eval(keep_expr, {"cells": cells_of(r)})}
        dropped = [r for r in rows if cells_of(r)[0] not in keep_first]
        for r in dropped:
            body = body.replace(r + "\n", "", 1)
        open(path, "w").write(text[:a] + body + text[b:])
        print(path, "kept", len(rows) - len(dropped), "of", len(rows))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:])
