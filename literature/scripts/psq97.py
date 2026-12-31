"""Gram matrices of the lattices of the codes C~31,1, ..., C~31,5 of [PSQ97], from their generator polynomials.

usage: python3 psq97.py OUTDIR      (needs SymPy; writes psq97_C31_1.json, ..., for fingerprint.py)

The factors f1, f2, f3 of x^31 - 1 over Z4 and the polynomials h are those printed in [PSQ97, §6(v)]. Independently of
them, orbits() finds that the cyclic self-dual codes of length 31 over Z4 whose residue code has dimension 10 form two
orbits under the multipliers x -> x^m; C~31,2 and C~31,3 are inequivalent [Har11, §3.1], so they are one of each.
C~31,4 and C~31,5 are the extended QR and RM codes (h = x - 1)."""
import json, os, sys
from itertools import product
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form

N = 31
F1, F2, F3 = [3, 2, 3, 0, 0, 1], [3, 3, 1, 3, 2, 1], [3, 3, 1, 0, 3, 1]      # from the constant term


def prod(*fs):
    a = [1]
    for f in fs:
        c = [0] * (len(a) + len(f) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(f):
                c[i + j] = (c[i + j] + x * y) % 4
        a = c
    return a


def recip(f):
    return [v * f[0] % 4 for v in f[::-1]]


def orbits():
    """Orbits of the 12 choices (a reciprocal pair of cyclotomic cosets for h, one coset from each other pair)."""
    coset = lambda a: frozenset(a * 2 ** i % N for i in range(5))
    pairs = [(1, 15), (3, 7), (5, 11)]
    todo = {frozenset(map(coset, c)) for i in range(3) for c in product(*(p for j, p in enumerate(pairs) if j != i))}
    assert len(todo) == 12
    sizes = []
    while todo:
        c = next(iter(todo))
        orb = {frozenset(frozenset(m * x % N for x in s) for s in c) for m in range(1, N)}
        sizes.append(len(orb)); todo -= orb
    return sizes


def gram(f, h):
    """The lattice (1/2){x : x mod 4 in C~}, C~ the extended and augmented code of (f h, 2 f g), g = recip(f)."""
    g = recip(f)
    assert prod(f, g, h) == [3] + [0] * 30 + [1]
    rows = [[1] * 32]
    for p in (prod(f, h), [2 * x % 4 for x in prod(f, g)]):
        p = p + [0] * (N - len(p))
        for i in range(N):
            r = [p[(j - i) % N] for j in range(N)]
            rows.append(r + [-sum(r) % 4])
    D = Matrix(rows) * Matrix(rows).T
    assert all(x % 4 == 0 for x in D) and all(D[i, i] % 8 == 0 for i in range(D.rows))
    B = hermite_normal_form(Matrix(rows + (4 * eye(32)).tolist()).T).T
    G = B * B.T / 4
    assert G.det() == 1 and all(x.is_Integer for x in G) and all(G[i, i] % 2 == 0 for i in range(32))
    return [[int(x) for x in r] for r in G.tolist()]


if __name__ == '__main__':
    assert orbits() == [6, 6]
    h2 = prod([3, 1], F3, recip(F3))
    h1 = prod(h2, F2, recip(F2))
    assert h1[::-1] == [1, 2, 3, 1, 1, 3, 0, 0, 3, 0, 3, 1, 0, 1, 0, 0, 1, 3, 3, 1, 2, 3]     # as printed, from x^21
    assert h2[::-1] == [1, 3, 2, 0, 3, 2, 2, 1, 0, 2, 1, 3]                                  # as printed, from x^11
    for name, f, h in (("psq97_C31_1", F1, h1), ("psq97_C31_2", prod(F1, F2), h2), ("psq97_C31_3", prod(F1, recip(F2)), h2),
                       ("psq97_C31_4", prod(F1, F2, F3), [3, 1]), ("psq97_C31_5", prod(F1, recip(F2), F3), [3, 1])):
        with open(os.path.join(sys.argv[1], name + '.json'), 'w') as out:
            json.dump(gram(f, h), out)
