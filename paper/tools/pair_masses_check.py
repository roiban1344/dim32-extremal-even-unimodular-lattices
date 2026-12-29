#!/usr/bin/env python3
"""Check, type by type, the mass of pairs (L, h) computed from the automorphism groups of the lattices
against the mass computed from the gluing lists of the first paper.

For a type t of element h (odd prime order p with fixed lattice of rank f and det p^s; involution
sigma != +-1 with fixed lattice of rank d), the pairs (L, h) with L extremal, up to isometry, satisfy
    sum_L #{h in Aut L of type t} / |Aut L|  =  sum over the extremal double cosets [phi] of 1/|Stab(phi)|
(Proposition 4.1 of the first paper).  The left side is computed here from the conjugacy classes of
Aut L (class size / |Aut L|, or 1/|C(h)|); the right side from the certificates
  odd-prime-masses.json           (extremal_mass of each of the 19 odd types)
  involution-gluing-masses.json   (types (15,17), (14,18), (12,20), (16,16))
  type-8-24-masses.json           (type (8,24): one double coset per K, Stab = {+-1} x Aut K)
Lattices outside the computed groups: Aut L = C2 x C2 (c2xc2-part.json: sigma, -sigma, |C| = 4) and
cyclic or quaternion groups (no element of odd prime order, no involution other than -1).
For d = 16 with F not isometric to K, the list of the pair (F, K) also gives the classes of -sigma
(the inverse gluing, the pair (K, F)), so it is counted twice.

Usage: pair_masses_check.py PUBLIC_REPO_DIR GROUPS_JSONL_GZ

PUBLIC_REPO_DIR is a checkout of github.com/roiban1344/rank-32-extremal-even-unimodular-lattices at the
tag v2026-11-14.2 (read: data/largest-groups.jsonl, certificates/).
GROUPS_JSONL_GZ is general-part-groups/groups.jsonl.gz, unpacked from the release asset
general-part-groups.tar of that tag.  Example:
  git clone -b v2026-11-14.2 https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices old
  tar xf general-part-groups.tar
  python3 pair_masses_check.py old general-part-groups/groups.jsonl.gz
"""
import gzip, json, re, sys
from collections import defaultdict
from fractions import Fraction as Fr


def vp(n, p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def is_odd_prime(n):
    return n > 2 and n % 2 and all(n % q for q in range(3, int(n ** 0.5) + 1, 2))


def main(repo, groups_gz):
    cert = f"{repo}/certificates"
    grp = defaultdict(Fr)  # key: ('odd', p, f, s) or ('inv', d)

    def add(order, rank, det, w):
        if is_odd_prime(order):
            grp[("odd", order, rank, vp(int(det), order) if rank else 0)] += w
        elif order == 2 and rank not in (0, 32):
            grp[("inv", rank)] += w

    seen = set()
    for line in gzip.open(groups_gz, "rt"):
        r = json.loads(line)
        seen.add(r["label"])
        for k in r["classes"]:
            add(k["order"], k["fixed_rank"], k["fixed_det"], Fr(k["size"], r["aut"]))
    for line in open(f"{repo}/data/largest-groups.jsonl"):
        b = json.loads(line)
        if b["label"] in seen:
            continue
        for k in b["profile"]["action_on_L"]["classes"]:
            add(k["order"], k["fixed"]["rank"], k["fixed"]["det"], Fr(1, k["centralizer"]))
    for x in json.load(open(f"{cert}/c2xc2-part.json"))["lattices"]:
        d = int(x["list_entry"].split("-")[0])
        grp[("inv", d)] += Fr(1, 4)
        grp[("inv", 32 - d)] += Fr(1, 4)

    lst = defaultdict(Fr)
    for t in json.load(open(f"{cert}/odd-prime-masses.json"))["types"]:
        lst[("odd", t["p"], t["f"], t["s"])] += Fr(t["extremal_mass"])
    for p in json.load(open(f"{cert}/involution-gluing-masses.json"))["pairs"]:
        d, e = p["type"]
        m = sum(Fr(1, int(st)) for st, ext in p["classes"] if ext)
        if d == e:
            lst[("inv", d)] += m if p["F"] == p["K"] else 2 * m
        else:
            lst[("inv", d)] += m
            lst[("inv", e)] += m
    k824 = sum(Fr(1, 2 * int(x["aut"])) for x in json.load(open(f"{cert}/type-8-24-masses.json"))["lattices"])
    lst[("inv", 8)] += k824
    lst[("inv", 24)] += k824

    ok = True
    for key in sorted(set(grp) | set(lst), key=str):
        a, b = grp.get(key, Fr(0)), lst.get(key, Fr(0))
        ok &= a == b
        print(key, "groups", a, "lists", b, "OK" if a == b else "DIFFER")
    print("all equal:", ok)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
