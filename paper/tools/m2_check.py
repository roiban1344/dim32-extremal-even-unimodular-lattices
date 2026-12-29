#!/usr/bin/env python3
"""Check  sum_L #{g in Aut L : g^2 = -1} / |Aut L|  =  M_2  over the extremal lattices of dimension 32.

M_2 = 4128748922231417/120324096000 is the rootless Gaussian mass (Theorem 4.5 of the first paper,
proved in its Appendix C by King's method over Z[i]).  A pair (L, g) with g^2 = -1 is a rootless
Hermitian Z[i]-lattice of rank 16 with U = C(g); grouping g and -g (complex conjugation) gives
sum over pairs of 1/|C(g)| = sum over the list of Proposition 4.6 of f/|U| = M_2.

Lattices with Aut L = {+-1} contribute 0, so only S (|Aut L| > 2) enters:
  C2 x C2 : 0
  C_{2^n} : 2/|G|               (the elements +-g of order 4)
  Q_{2^n} : (2 + 2^{n-1})/|G|   (+-x^{2^{n-3}} and the 2^{n-1} elements y x^i)
  others  : classes of order 4 with frame shape 4^16 2^-16 (char. poly (t^2+1)^16), from the
            conjugacy classes of the full group (release asset general-part-groups.tar, and
            data/largest-groups.jsonl for the groups with |Aut L| > 10^7).

Usage: m2_check.py PUBLIC_REPO_DIR GROUPS_JSONL_GZ

PUBLIC_REPO_DIR is a checkout of github.com/roiban1344/rank-32-extremal-even-unimodular-lattices at the
tag v2026-11-14.2 (read: data/classified-lattices.jsonl, data/largest-groups.jsonl).
GROUPS_JSONL_GZ is general-part-groups/groups.jsonl.gz, unpacked from the release asset
general-part-groups.tar of that tag.  Example:
  git clone -b v2026-11-14.2 https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices old
  tar xf general-part-groups.tar
  python3 m2_check.py old general-part-groups/groups.jsonl.gz
"""
import gzip, json, sys
from fractions import Fraction as Fr

M2 = Fr(4128748922231417, 120324096000)
FRAME = "4^16 2^-16"


def norm(s):
    return " ".join(s.split())


def main(repo, groups_gz):
    gen = {}
    for line in gzip.open(groups_gz, "rt"):
        r = json.loads(line)
        n = sum(k["size"] for k in r["classes"] if k["order"] == 4 and norm(k["frame"]) == FRAME)
        gen[r["label"]] = Fr(n, r["aut"])
    big = {}
    for line in open(f"{repo}/data/largest-groups.jsonl"):
        b = json.loads(line)
        cls = b["profile"]["action_on_L"]["classes"]
        s = sum(Fr(1, k["centralizer"]) for k in cls if k["order"] == 4 and norm(k["frame"]) == FRAME)
        if b["label"] in gen:
            assert gen[b["label"]] == s, b["label"]  # the two sources agree where both exist
        big[b["label"]] = s
    parts = {}
    for line in open(f"{repo}/data/classified-lattices.jsonl"):
        r = json.loads(line)
        a, part, st = r["aut"], r["part"], r["group"]["structure"]
        if part == "c2xc2":
            x = Fr(0)
        elif part == "cyclic-quaternion":
            x = Fr(2, a) if st.startswith("C") else Fr(2 + a // 2, a)
            assert st[0] in "CQ", st
        else:
            x = big[r["label"]] if r["label"] in big else gen[r["label"]]
        parts[part] = parts.get(part, Fr(0)) + x
    total = sum(parts.values())
    for k, v in parts.items():
        print(f"{k}: {v} = {float(v):.6f}")
    print(f"total: {total} = {float(total):.6f}")
    print(f"M_2:   {M2} = {float(M2):.6f}")
    print("equal:", total == M2)
    return 0 if total == M2 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1], sys.argv[2]))
