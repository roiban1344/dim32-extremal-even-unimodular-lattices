"""Check rows of lattices*.jsonl(.gz) with the Python standard library only, in exact arithmetic.

    python3 check_rows.py FILE...              every check
    python3 check_rows.py --provisional FILE   accept labels ending in x<8 hexadecimal digits (sample data)

For each row: the fields and the label; G even, positive definite (Sylvester's criterion), of determinant 1 and without
vectors of norm 2 (integer arithmetic only);
sum k a_k = 2422418400; the fingerprint; every generator an integer matrix and an isometry, and one of them not +-1; label_v2 = 32.<aut_order>.<i>;
two_rank and element_types consistent with
aut_order; number between 1 and 11044268. Over all files: labels, numbers, earlier labels and fingerprints distinct.
Not checked: that a is the frame distribution of G, that aut_order is |Aut L|, and that the list is complete."""
import gzip
import hashlib
import json
import re
import sys
from math import isqrt

NORM8_PAIRS = 2422418400
ROWS = 11044268      # the length of the full list
REQUIRED = {"label", "number", "aut_order", "element_types", "k_max", "a", "fingerprint", "source", "names", "literature",
            "gram_lower"}
NONTRIVIAL = {"two_rank", "label_v2", "small_group_id", "group_name", "generators"}  # two_rank: in every row, checked
# by group_problems
ELEMENT_TYPES = ["odd-prime", "involution", "square-minus-1"]


def fingerprint(a):
    text = json.dumps([[k * (k - 1) // 2, n] for k, n in enumerate(a, 1) if k >= 2 and n], separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()[:32]


INDEX = [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(32)] for i in range(32)]


def gram(row):
    g = row["gram_lower"]
    return [[g[k] for k in r] for r in INDEX]


def bareiss(G):
    """The fraction-free (Bareiss) elimination of G: (U, D) with D[i] the leading principal minor of order i + 1 and
    U upper triangular, U[i][i] = D[i], such that x^T G x = sum_i (U[i] x)^2 / (D[i-1] D[i]) with D[-1] = 1.
    None if some D[i] <= 0, that is, if G is not positive definite (Sylvester's criterion). Integers only."""
    n = len(G)
    M = [list(r) for r in G]
    U, D, prev = [], [], 1
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return None
        U.append([0] * k + M[k][k:])
        D.append(p)
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * p - M[i][k] * M[k][j]) // prev   # exact division (Sylvester's identity)
        prev = p
    return U, D


def has_short_vector(U, D, bound):
    """whether some nonzero integer x has x^T G x <= bound, by Fincke-Pohst enumeration in integers.
    With (U, D) from bareiss, x^T G x = sum_i y_i^2 / (D[i-1] D[i]) with the integers y_i = U[i] x. The tail
    E_i = D[i-1] sum_(j >= i) y_j^2 / (D[j-1] D[j]) is an integer (x^T M x for the matrix M of stage i of the
    elimination), and D[i] E_i = y_i^2 + D[i-1] E_(i+1), E_n = 0. So "the tail from i on is <= bound" reads
    y_i^2 <= D[i-1] (bound D[i] - E_(i+1))."""
    n = len(D)
    x = [0] * n

    def descend(i, E, zero):              # E = E_(i+1); zero: x_j = 0 for all j > i
        if i < 0:
            return not zero
        Di, Dm, Ui = D[i], (D[i - 1] if i else 1), U[i]
        s = 0
        for j in range(i + 1, n):
            if x[j]:
                s += Ui[j] * x[j]
        r = isqrt(Dm * (bound * Di - E))                         # |y_i| <= r with y_i = D[i] x_i + s
        lo, hi = -((r + s) // Di), (r - s) // Di
        for v in range(max(lo, 0) if zero else lo, hi + 1):    # one of x, -x is enough
            x[i] = v
            y = Di * v + s
            t, rest = divmod(y * y + Dm * E, Di)
            assert rest == 0
            if descend(i - 1, t, zero and v == 0):
                return True
        x[i] = 0
        return False

    return descend(n - 1, 0, True)


def is_integer_matrix(g):
    return (type(g) is list and len(g) == 32
            and all(type(r) is list and len(r) == 32 and all(type(x) is int for x in r) for r in g))


def is_isometry(g, G):
    n = range(32)
    Gg = [[sum(G[i][k] * g[k][j] for k in n if g[k][j]) for j in n] for i in n]
    return all(sum(g[k][i] * Gg[k][j] for k in n if g[k][i]) == G[i][j] for i in n for j in n)


def group_problems(row):
    """Check the form of group attributes and necessary conditions for a finite subgroup of GL(32,Z)
    containing the central involution -I. This does not compute Aut L or identify a SmallGroup."""
    n, r, t = row["aut_order"], row.get("two_rank"), row["element_types"]
    if type(n) is not int or n < 2 or n % 2:
        return ["aut_order must be a positive even integer >= 2"]
    out = []
    rank_known = "two_rank" in row
    if not rank_known:
        out.append("two_rank is missing")
    if rank_known and type(r) is not int:
        out.append("types of aut_order, two_rank, element_types")
    if type(t) is not list or any(type(x) is not str for x in t):
        out.append("types of aut_order, two_rank, element_types")
    elif t != [x for x in ELEMENT_TYPES if x in t]:
        out.append("element_types")
    else:
        v2 = (n & -n).bit_length() - 1
        valid_rank = rank_known and type(r) is int
        if valid_rank and not 1 <= r <= min(32, v2):
            out.append("two_rank")
        odd, inv, sq = (x in t for x in ELEMENT_TYPES)
        # Cauchy; -I central; a Sylow 2-subgroup of order >=4 with a unique involution
        # contains an element of order 4, whose square must be -I.
        # If a Sylow 2-subgroup is elementary abelian (rank=v2), it contains no element of order 4.
        if (odd != (n >> v2 > 1)
                or (valid_rank and inv != (r >= 2))
                or (inv and v2 < 2) or (sq and v2 < 2)
                or (v2 >= 2 and not inv and not sq)
                or (sq and ((valid_rank and r == v2) or (inv and v2 == 2)))
                or (n > 2 and not t)):
            out.append("element_types and aut_order or two_rank do not agree")
    if "small_group_id" in row:
        sid = row["small_group_id"]
        if (n == 2 or type(sid) is not list or len(sid) != 2
                or any(type(x) is not int or x < 1 for x in sid) or sid[0] != n):
            out.append("small_group_id")
    if "group_name" in row and (n == 2 or type(row["group_name"]) is not str or not row["group_name"]):
        out.append("group_name")
    return out


def order_key(row):
    """the rows of the list are sorted by this key, compared as integers from left to right"""
    return row["aut_order"], row["k_max"], *row["a"][:0:-1]


def problems(row, provisional=False, extremal=None):
    """the problems of one row; extremal, if given, is a function gram_lower -> "ok", "not positive definite",
    "det <d>", "norm 2" or "overflow" (the C program verify/extremal.c) used in place of bareiss and
    has_short_vector"""
    keys = set(row)
    trivial = row.get("aut_order") == 2
    if REQUIRED - keys or keys - REQUIRED - NONTRIVIAL:
        return ["fields: %s" % sorted((REQUIRED - keys) | (keys - REQUIRED - NONTRIVIAL))]
    out = []
    if trivial == ("generators" in keys) or trivial == ("label_v2" in keys):
        out.append("aut_order, generators and label_v2 do not agree")
    out += group_problems(row)
    if not trivial and "label_v2" in keys and not (type(row["label_v2"]) is str and re.fullmatch(
            r"32\.%s\.[1-9][0-9]*" % row["aut_order"], row["label_v2"])):
        out.append("label_v2 is not 32.<aut_order>.<i>")
    # An invalid order would also break label formatting or later arithmetic.
    if type(row["aut_order"]) is not int or row["aut_order"] < 2 or row["aut_order"] % 2:
        return out
    a, k = row["a"], row["k_max"]
    if k != len(a) or not a or a[-1] <= 0:
        return out + ["k_max is not the length of a"]
    last = "([1-9][0-9]*|x[0-9a-f]{8})" if provisional else "[1-9][0-9]*"
    if not re.fullmatch(r"32\.%d\.%d\.%d\.%s" % (row["aut_order"], k, a[-1], last), row["label"]):
        out.append("label")
    if type(row["number"]) is not int or not 1 <= row["number"] <= ROWS:
        out.append("number")
    if sum(i * n for i, n in enumerate(a, 1)) != NORM8_PAIRS:
        out.append("sum k a_k")
    if fingerprint(a) != row["fingerprint"]:
        out.append("fingerprint")
    if len(row["gram_lower"]) != 528 or any(type(x) is not int for x in row["gram_lower"]):
        return out + ["gram_lower is not a list of 528 integers"]
    G = gram(row)
    if any(G[i][i] % 2 for i in range(32)):
        out.append("G is not even")
    fast = extremal(row["gram_lower"]) if extremal else "overflow"
    if fast == "not positive definite":
        return out + ["G is not positive definite"]
    if fast.startswith("det "):
        out.append("det G = %s" % fast[4:])
    elif fast == "norm 2":
        out.append("L has a vector of norm 2")
    elif fast != "ok":
        ud = bareiss(G)
        if ud is None:
            return out + ["G is not positive definite"]
        if ud[1][-1] != 1:
            out.append("det G = %s" % ud[1][-1])
        elif has_short_vector(*ud, 2):
            out.append("L has a vector of norm 2")
    if "generators" in keys:
        one = [[int(i == j) for j in range(32)] for i in range(32)]
        minus = [[-x for x in r] for r in one]
        if type(row["generators"]) is not list or all(g in (one, minus) for g in row["generators"]):
            return out + ["generators has no element other than +-1"]
    for i, g in enumerate(row.get("generators", ())):
        # g^T G g = G alone also holds for rational matrices that do not map the lattice to itself
        if not is_integer_matrix(g):
            out.append("generator %d is not a 32 x 32 matrix of integers" % i)
        elif not is_isometry(g, G):
            out.append("generator %d is not an isometry" % i)
    return out


def main(args):
    provisional = "--provisional" in args
    files = [f for f in args if f != "--provisional"]
    if not files:
        sys.exit(__doc__)
    labels, numbers, prints, old, rows, bad = set(), set(), set(), set(), 0, 0
    for name in files:
        with (gzip.open if name.endswith(".gz") else open)(name, "rt") as f:
            for number, line in enumerate(f, 1):
                row = json.loads(line)
                rows += 1
                found = problems(row, provisional)
                if row.get("label") in labels:
                    found.append("repeated label")
                if str(row.get("number")) in numbers:
                    found.append("repeated number")
                numbers.add(str(row.get("number")))
                if row.get("fingerprint") in prints:
                    found.append("repeated fingerprint")
                if "label_v2" in row:
                    if str(row["label_v2"]) in old:
                        found.append("repeated label_v2")
                    old.add(str(row["label_v2"]))
                labels.add(row.get("label"))
                prints.add(row.get("fingerprint"))
                if found:
                    bad += 1
                    print(f"{name}:{number}: {row.get('label')}: {'; '.join(found)}")
    print(f"{rows} rows, {bad} with problems")
    return 1 if bad or not rows else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
