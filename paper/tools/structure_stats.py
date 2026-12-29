"""Numbers of Section 7 and the data of Figures fig:kmax and fig:frame-distributions, from all rows.

Usage: python3 tools/structure_stats.py lattices-*.jsonl.gz
Reads the rows of the list [Data] (one JSON object per line) and prints
  - the number of classes for each k_max, separately for the TALs (|Aut L| = 2) and the NTALs,
    which is the table of Proposition prop:kmax and the data of Figure fig:kmax;
  - the classes with k_max <= 11 (label, |Aut L|);
  - for each prime p, the number of classes with p dividing |Aut L| (Proposition prop:primes);
  - the frame distributions a_k of 32.2.11.224.1 (L_11) and of BW_32 (Figure fig:frame-distributions);
  - the number of classes with 2^j <= |Aut L| < 2^(j+1) for each j (the figure of the orders |Aut L| in Section 6).
Only the fields label, aut_order, k_max and a are read.  The files are read in parallel.
"""
import collections
import gzip
import json
import multiprocessing
import re
import sys

FIELDS = re.compile(r'"label":\s*"([^"]+)".*?"aut_order":\s*(\d+).*?"k_max":\s*(\d+)')
SHOW = {"32.2.11.224.1", "32.48126558103142400.32.2295.1"}


def primes(n):
    out, p = set(), 2
    while p * p <= n:
        while n % p == 0:
            out.add(p)
            n //= p
        p += 1
    if n > 1:
        out.add(n)
    return out


def one(path):
    kmax = {"TAL": collections.Counter(), "NTAL": collections.Counter()}
    prime, low, shown, rows, bins = collections.Counter(), [], {}, 0, collections.Counter()
    with gzip.open(path, "rt") as f:
        for line in f:
            m = FIELDS.search(line, 0, 400)
            label, aut, k = m.group(1), int(m.group(2)), int(m.group(3))
            rows += 1
            bins[aut.bit_length() - 1] += 1
            kmax["TAL" if aut == 2 else "NTAL"][k] += 1
            for p in primes(aut // 2) if aut > 2 else ():
                prime[p] += 1
            if k <= 11:
                low.append((k, aut, label))
            if label in SHOW:
                shown[label] = json.loads(line)["a"]
    return rows, kmax, prime, low, shown, bins


def main(paths):
    with multiprocessing.Pool() as pool:
        parts = pool.map(one, paths)
    rows = sum(p[0] for p in parts)
    kmax = {"TAL": collections.Counter(), "NTAL": collections.Counter()}
    prime, low, shown, bins = collections.Counter(), [], {}, collections.Counter()
    for _, km, pr, lo, sh, bi in parts:
        bins.update(bi)
        for c in kmax:
            kmax[c].update(km[c])
        prime.update(pr)
        low += lo
        shown.update(sh)
    print("rows", rows)
    for c in ("TAL", "NTAL"):
        print("k_max", c, dict(sorted(kmax[c].items())))
    print("k_max<=11 by k", dict(sorted(collections.Counter(k for k, _, _ in low).items())))
    print("k_max<=11 TALs", [l for k, a, l in low if a == 2])
    print("k_max=10", sorted((a, l) for k, a, l in low if k == 10))
    print("primes dividing |Aut L|/2 (classes)", dict(sorted(prime.items())))
    print("|Aut L| in [2^j, 2^(j+1)) (j: classes)", dict(sorted(bins.items())))
    for label in sorted(shown):
        print("a_k", label, shown[label])


if __name__ == "__main__":
    main(sys.argv[1:])
