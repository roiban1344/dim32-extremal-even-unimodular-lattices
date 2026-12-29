"""Build one row of lattices*.jsonl from a Gram matrix and a frame distribution (needs cypari2).

make_row reduces the Gram matrix with LLL, carries the generators to the new basis and derives a, k_max and the
fingerprint, so every producer of rows writes the same form."""
import hashlib
import json

import cypari2

PARI = cypari2.Pari()
NORM8_PAIRS = 2422418400  # half the number of vectors of norm 8, the coefficient of q^4 in the theta series
KEYS = ("label", "number", "aut_order", "two_rank", "element_types", "k_max", "a", "fingerprint", "source", "names",
        "literature", "gram_lower", "label_v2", "small_group_id", "group_name", "generators")
ELEMENT_TYPES = ("odd-prime", "involution", "square-minus-1")


def fingerprint(a):
    """a = [a_1, ..., a_{k_max}]"""
    text = json.dumps([[k * (k - 1) // 2, n] for k, n in enumerate(a, 1) if k >= 2 and n], separators=(",", ":"))
    return hashlib.sha256(text.encode()).hexdigest()[:32]


def frame_distribution(hist0):
    """[a_1, ..., a_{k_max}] from the scanner's histogram [[k(k-1)/2, a_k], ...] (k >= 2)"""
    count = {}
    for m, n in hist0:
        k = next(k for k in range(2, 33) if k * (k - 1) // 2 == m)
        count[k] = n
    count[1] = NORM8_PAIRS - sum(k * n for k, n in count.items())
    return [count.get(k, 0) for k in range(1, max(count) + 1)]


def matrix(rows):
    return PARI.matrix(len(rows), len(rows[0]), [int(x) for r in rows for x in r])


def lists(m):
    return [[int(m[i, j]) for j in range(32)] for i in range(32)]


def make_row(gram, hist0, *, aut_order=2, two_rank=1, element_types=(), source, names=(), literature=(), index, number,
             generators=None, label_v2=None, small_group_id=None, group_name=None):
    """gram, generators: 32 x 32 lists of rows; index: the last field of the label; number:
    the position in the list, from 1 (README.md, Order of the rows). The defaults of two_rank and
    element_types are those of Aut L = {+-1}."""
    if set(element_types) - set(ELEMENT_TYPES):
        raise ValueError("unknown element type")
    G = matrix(gram)
    U = PARI.qflllgram(G)
    if len(U) != 32:
        raise ValueError("the Gram matrix is not positive definite")
    R = lists(PARI.mattranspose(U) * G * U)
    a = frame_distribution(hist0)
    row = {
        "label": f"32.{aut_order}.{len(a)}.{a[-1]}.{index}", "number": number, "aut_order": aut_order, "two_rank": two_rank,
        "element_types": [t for t in ELEMENT_TYPES if t in element_types], "k_max": len(a),
        "a": a, "fingerprint": fingerprint(a), "source": source, "names": list(names), "literature": list(literature),
        "gram_lower": [R[i][j] for i in range(32) for j in range(i + 1)],
        "label_v2": label_v2, "small_group_id": small_group_id, "group_name": group_name,
    }
    if generators is not None:
        V = U ** -1
        row["generators"] = [lists(V * matrix(g) * U) for g in generators]
    return {k: row[k] for k in KEYS if row.get(k) is not None}


def dump(row):
    return json.dumps(row, separators=(",", ":"))
