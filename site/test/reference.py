"""Counts for the queries of queries.json, taken directly from the rows, and a check of fp.bin against every row.

usage: python3 test/reference.py ROWS SEARCH_FILES > counts.json   (about 4 minutes on 4 cores)

Shares no code with build.py and search.js."""
import glob, gzip, json, os, sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
QUERIES = json.load(open(os.path.join(HERE, "queries.json")))
KINDS = {"odd-prime": 1, "involution": 2, "square-minus-1": 4}


def odd_part(n):
    return n // (n & -n)


def test(q, r):
    a, order = r["a"], r["aut_order"]
    at = lambda k: a[k - 1] if k <= len(a) else 0
    name = r.get("group_name", "C2" if order == 2 else "").replace(" ", "").lower()
    ident = r.get("small_group_id", [2, 1] if order == 2 else None)
    return ((order >= int(q["autMin"]) if "autMin" in q else True)
            and (order <= int(q["autMax"]) if "autMax" in q else True)
            and q.get("kMin", 1) <= len(a) <= q.get("kMax", 32)
            and ("trivial" not in q or q["trivial"] == (order == 2))
            and all(order % p == 0 for p in q.get("primes", []))
            and ("two" not in q or q["two"] == (odd_part(order) == 1))
            and all(not q.get("kinds", 0) & bit or t in r["element_types"] for t, bit in KINDS.items())
            and ("rankMin" not in q or r.get("two_rank", -1) >= q["rankMin"])
            and ("rankMax" not in q or r.get("two_rank", 99) <= q["rankMax"])
            and ("group" not in q or (json.loads(q["group"]) == ident if q["group"][0] == "[" else q["group"].replace("×", "x").replace(" ", "").lower() == name))
            and all(c["min"] <= at(c["k"]) <= c.get("max", 1 << 40) for c in q.get("a", []))
            and ("literature" not in q or bool(r["literature"])))


def count(path):
    n, fps = [0] * len(QUERIES), []
    for line in gzip.open(path):
        g, tail = line.index(b',"gram_lower"'), b"}"
        e = line.index(b"]", g)
        if line[e + 1:e + 2] == b",":           # label_v2, small_group_id, group_name without the generators
            tail = line[e + 1:line.index(b',"generators"')] + b"}"
        r = json.loads(line[:g] + tail)
        fps.append(bytes.fromhex(r["fingerprint"]))
        for i, q in enumerate(QUERIES):
            n[i] += test(q, r)
    return n, b"".join(fps)


def main():
    rows, search = sys.argv[1:]
    with ProcessPoolExecutor() as ex:
        parts = list(ex.map(count, sorted(glob.glob(os.path.join(rows, "lattices-*.jsonl.gz")))))
    fps = np.frombuffer(b"".join(p[1] for p in parts), "u1").reshape(-1, 16)
    rec = np.fromfile(os.path.join(search, "fp.bin"), "u1").reshape(-1, 10)
    index = np.fromfile(os.path.join(search, "fp-index.bin"), "<u4").astype(np.int64)
    row = rec[:, 6:].copy().view("<u4").ravel()
    prefix = np.repeat(np.arange(65536), np.diff(index))
    assert len(rec) == len(fps) and (np.bincount(row, minlength=len(fps)) == 1).all(), "fp.bin: rows"
    assert (fps[row, 0].astype(int) * 256 + fps[row, 1] == prefix).all() and (fps[row, 2:8] == rec[:, :6]).all(), "fp.bin"
    print(f"fp.bin agrees with all {len(fps)} rows", file=sys.stderr)
    json.dump([sum(p[0][i] for p in parts) for i in range(len(QUERIES))], sys.stdout)
    print()


if __name__ == "__main__":
    main()
