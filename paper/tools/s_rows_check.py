#!/usr/bin/env python3
"""Check that the rows of the list with |Aut L| > 2 are the lattices of S as they were classified, one row for each.

Usage: s_rows_check.py [--partial] DATABASE CLASSIFIED LATTICES...

DATABASE    the earlier database of S [D]: the directory database-v2/ of the release asset database-v2.tar.gz (every
            *.jsonl.gz but index.jsonl.gz is read), or one file of JSON lines in the same form (.gz or not). A line has
            the earlier label (label, or label_v2), gram (the 528 entries of the upper triangle, row by row) and
            generators (each the 1024 entries of a matrix in the basis of gram, row by row). 32 x 32 lists of rows are
            also accepted for the matrices
CLASSIFIED  data/classified-lattices.jsonl of the repository of the same release: label and aut, the order of Aut L from
            the classification (Theorem 1.2)
LATTICES    the files of the list that hold rows with aut_order > 2 (lattices-12.jsonl.gz, lattices-13.jsonl.gz)
--partial   for tests on a part of S: do not require 143,329 rows

DATABASE and CLASSIFIED are in the release v2026-11-14.2 of
https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices.

The key is the earlier label, label_v2 in the rows. Each of these must hold:
  1. there are 143,329 rows; the labels of DATABASE, of CLASSIFIED and of the rows are the same set, and no label repeats;
  2. aut_order of the row is the order in CLASSIFIED;
  3. the Gram matrix G' of the row is U^T G U for the G of DATABASE and an integer matrix U with det U = 1 or -1
     (U from PARI's qflllgram, as in data/make_row.py), so the row is the same lattice;
  4. the generators of the row are U^-1 g U for the generators g of DATABASE, so they generate the same group.
Needs cypari2 (another version of PARI may find another reduced basis; then 3 and 4 fail without an error in the
data). About 5 minutes on 4 cores. Exit status 0 if all hold."""
import gzip
import hashlib
import json
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "data"))


ROWS = 143329      # the number of lattices of S


def lines(path):
    if Path(path).is_dir():
        for f in sorted(Path(path).glob("*.jsonl.gz")):
            if f.name != "index.jsonl.gz":
                yield from lines(str(f))
        return
    with (gzip.open if path.endswith(".gz") else open)(path, "rt") as f:
        yield from f


def rows32(m):
    """a 32 x 32 matrix as a list of rows, from the 528 entries of its upper triangle, from its 1024 entries or from
    its rows"""
    if len(m) == 528:
        at = [i * 32 - i * (i - 1) // 2 - i for i in range(32)]     # the entry (i, j), i <= j, is m[at[i] + j]
        return [[m[at[min(i, j)] + max(i, j)] for j in range(32)] for i in range(32)]
    if len(m) == 1024:
        return [m[32 * i:32 * i + 32] for i in range(32)]
    if len(m) == 32 and all(len(r) == 32 for r in m):
        return m
    raise ValueError(f"not a 32 x 32 matrix: a list of {len(m)}")


def digest(x):
    return hashlib.sha256(json.dumps(x).encode()).hexdigest()


def reduced(line):
    """a line of DATABASE: label, digests of the Gram matrix and of the generators in the reduced basis, |det U|"""
    import make_row as m
    r = json.loads(line)
    G = m.matrix(rows32(r["gram"]))
    U = m.PARI.qflllgram(G)
    R, V = m.lists(m.PARI.mattranspose(U) * G * U), U ** -1
    generators = [m.lists(V * m.matrix(rows32(g)) * U) for g in r["generators"]]
    return (r["label_v2"] if "label_v2" in r else r["label"], digest([R[i][j] for i in range(32) for j in range(i + 1)]),
            digest(generators), abs(int(m.PARI.matdet(U))))


def listed(line):
    """a line of LATTICES: label_v2, aut_order, digests of gram_lower and generators; None if aut_order is 2"""
    if '"aut_order":2,' in line[:200]:
        return None
    r = json.loads(line)
    return r["label_v2"], r["aut_order"], digest(r["gram_lower"]), digest(r["generators"])


def main(partial, database, classified, *lattices):
    # maxtasksperchild: cypari2 does not free every matrix
    with Pool(maxtasksperchild=20) as pool:
        rows = [r for f in lattices for r in pool.imap(listed, lines(f), 256) if r]
        S = list(pool.imap(reduced, lines(database), 64))
    order = [(r["label"], r["aut"]) for r in map(json.loads, lines(classified))]
    n, G, C = len(rows), {s[0]: s[1:] for s in S}, dict(order)
    same = {r[0] for r in rows} == set(G) == set(C) and n == len(S) == len(order) == len(G)
    counts = {
        "order of the classification": sum(C.get(r[0]) == r[1] for r in rows),
        "Gram matrix equivalent, det U = +-1": sum(r[0] in G and G[r[0]][0] == r[2] and G[r[0]][2] == 1 for r in rows),
        "generators carried over": sum(r[0] in G and G[r[0]][1] == r[3] for r in rows),
    }
    whole = n == ROWS
    print(f"{n} rows with aut_order > 2 (expected: {ROWS}{', not required with --partial' if partial else ''})")
    print(f"entries of DATABASE: {len(S)}, of CLASSIFIED: {len(order)}; the labels correspond one to one: {same}")
    for name, k in counts.items():
        print(f"{name}: {k} of {n}")
    return 0 if same and n and (whole or partial) and all(k == n for k in counts.values()) else 1


if __name__ == "__main__":
    args = [x for x in sys.argv[1:] if x != "--partial"]
    if len(args) < 3:
        sys.exit(__doc__)
    sys.exit(main("--partial" in sys.argv, *args))
