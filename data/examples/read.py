"""python3 read.py FILE (.jsonl or .jsonl.gz): read every row, print label, |Aut L|, k_max and the trace of G"""
import gzip
import json
import sys


def gram(row):
    g = row["gram_lower"]
    return [[g[max(i, j) * (max(i, j) + 1) // 2 + min(i, j)] for j in range(32)] for i in range(32)]


open_text = gzip.open if sys.argv[1].endswith(".gz") else open
for row in map(json.loads, open_text(sys.argv[1], "rt")):
    G = gram(row)
    print(row["label"], row["aut_order"], row["k_max"], sum(G[i][i] for i in range(32)))
