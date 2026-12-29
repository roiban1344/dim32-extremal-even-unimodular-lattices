"""Numbers of Section 7 that come from the NTAL rows.

Usage: python3 tools/ntal_stats.py ntal.*.jsonl.gz
Prints the k_max distribution of the NTALs, the classes with k_max <= 11,
the primes dividing |Aut L| with their numbers of classes, whether every NTAL
with k_max >= 17 has an involution other than -1, and the share of the NTALs
in King's mass m.
"""
import collections
import gzip
import json
import sys
from fractions import Fraction

M = Fraction(1310037331282023326658917, 238863431761920000)  # King 2003, Table 1
TOTAL = 11044268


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


def main(paths):
    kmax, prime, low = collections.Counter(), collections.Counter(), []
    big_without_involution, n, mass = 0, 0, Fraction(0)
    for path in paths:
        with gzip.open(path, "rt") as f:
            for line in f:
                row = json.loads(line)
                a, k = row["aut_order"], row["k_max"]
                n += 1
                mass += Fraction(1, a)
                kmax[k] += 1
                for p in primes(a):
                    prime[p] += 1
                if k <= 11:
                    low.append((k, a))
                if k >= 17 and "involution" not in row["element_types"]:
                    big_without_involution += 1
    print("NTALs", n)
    print("k_max", dict(sorted(kmax.items())))
    print("k_max<=11 (k, |Aut|)", sorted(low)[:10], "...", len(low))
    print("primes", dict(sorted(prime.items())))
    print("k_max>=17 without involution", big_without_involution)
    print("share of classes %.4f, share of mass %.4f" % (n / TOTAL, mass / M))


if __name__ == "__main__":
    main(sys.argv[1:])
