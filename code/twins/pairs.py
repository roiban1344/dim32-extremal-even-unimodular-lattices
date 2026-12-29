"""Match glue rows, retain each driver's basis, then align the two mod-2 spaces."""
import argparse
from pathlib import Path
from time import perf_counter
import json

import numpy as np
import build
from disc import Disc

I = np.eye(32, dtype=np.int64)
D = 11


def match(rows, k, cand, window):
    # The two fixtures have groups (4,4,2^10) and (8,2^12), respectively.
    mask = {12: 0x1400, 13: 0x3000}[k]
    if len(set(cand & mask)) != 1 or len(set(rows[:, k])) != 1:
        raise ValueError('candidate coset or spin not fixed')
    groups = [set(map(int, cand[r[:k]])) for r in rows]
    if any(len(a) != k for a in groups):
        raise ValueError('repeated candidate')
    used = set()
    for i, a in enumerate(groups):
        if i in used:
            continue
        for j in range(i+1, min(i+1+window, len(groups))):
            if j in used:
                continue
            left, right = a-groups[j], groups[j]-a
            if not left:
                continue
            x = min(left)
            delta = next((x ^ y for y in sorted(right)
                          if all(c ^ x ^ y in right for c in left)), None)
            if delta is not None:
                used.add(j)
                yield i, j, delta
                break


def arrays(tables, k):
    t = tables/f't{k}'
    tag = '_2048' if k == 12 else ''
    rows = np.fromfile(t/f'reps{tag}_0.bin', '<u2').reshape(-1, k+2)
    cand = np.fromfile(t/f'cand{tag}.bin', '<i4')
    return np.load(t/'GC.npy', allow_pickle=True).astype(np.int64), rows, cand


def ints(m):
    if build.pari.denominator(m) != 1:
        raise ValueError('nonintegral transition')
    return np.array(m.python(), dtype=np.int64)


def basis(gc, dc, k, c):
    # Same HNF and LLL as build.build. Keep the rational basis, too.
    d = build.Dk_basis(k)
    g = np.zeros((32, 32), dtype=np.int64)
    g[:k, :k] = 2*d.T @ d
    g[k:, k:] = gc
    x = np.zeros((32, k+1), dtype=np.int64)
    x[:k, :k] = d.T
    x[:k, k] = d.sum(axis=0)//2
    for j, idx in enumerate(c):
        x[k:, j] = dc.W @ np.array(dc.unindex(idx), dtype=object)
    q = build.M(g)
    z = build.pari.matconcat([q**-1 * build.M(x), build.pari.matid(32)])
    den = build.pari.denominator(z)
    b = build.pari.mathnf(z*den)/den
    b = b * build.pari.qflllgram(b.mattranspose()*q*b)
    gram = b.mattranspose()*q*b
    if gram.matdet() != 1:
        raise ValueError('determinant')
    return b, ints(gram)


def direction(t):
    rows = np.unique(t.T % 2, axis=0)
    nonzero = rows[rows.any(axis=1)]
    if len(nonzero) != 1:
        raise ValueError('intersection does not have index two')
    return nonzero[0]


def complete(g, u, v):
    # Add the radical direction and its singular partner.
    e = I[np.flatnonzero(g @ v % 2)[0]].copy()
    e ^= (u @ np.roll(u.T @ g @ e, 15)) % 2
    if (e @ g @ e) % 4:
        e ^= v
    b = np.insert(u, D, v, axis=1)
    b = np.insert(b, D+16, e, axis=1)
    if not np.array_equal(b.T @ g @ b % 2, np.roll(I, 16, axis=0)):
        raise ValueError('symplectic basis')
    return b


def align(g, h, t):
    if not np.array_equal(t.T @ g @ t, 4*h):
        raise ValueError('Gram mismatch')
    s = ints(4*build.M(t)**-1)
    v, w = direction(t), direction(s)
    a = g @ v % 2
    i = np.flatnonzero(a)[0]
    j = next(j for j in np.flatnonzero(v) if j != i)
    m = I.copy()
    m[i] ^= a
    u = np.delete(m, [i, j], axis=1).T.copy()
    for i in range(15):
        z = np.flatnonzero(u[i+1:] @ g @ u[i] % 2)[0] + i+1
        u[[i+15, z]] = u[[z, i+15]]
        for x, y in ((i, i+15), (i+15, i)):
            coef = u @ g @ u[x] % 2
            coef[y] = 0
            u ^= coef[:, None]*u[y]
    u = u.T
    # Mix the Lagrangian before the 12-bit projection, with the same shear on both sides.
    shear = np.fromfunction(lambda i, j: ((0x9e3779b9*(1+17*(i+j)+i*j)) >> 30) & 1,
                            (15, 15), dtype=np.int64)
    u[:, :15] ^= (u[:, 15:] @ shear) % 2
    if (s @ u % 2).any():
        raise ValueError('not in intersection')
    return complete(g, u, v), complete(h, (s @ u // 2) % 2, w)


def make(gc, dc, k, rows, cand, pair):
    i, j, delta = pair
    a, b = [list(map(int, cand[rows[z, :k]])) for z in (i, j)]
    spin = int(rows[i, k])
    start = perf_counter()
    left, g = basis(gc, dc, k, a+[spin])
    right, h = basis(gc, dc, k, b+[spin])
    perm = [b.index(x if x in b else x ^ delta) for x in a]
    d = build.M(build.Dk_basis(k))
    p = build.M(I[:k, :k][perm])
    f = build.pari.matid(32)
    permuted = d**-1*p*d
    for l in range(k):
        for z in range(k):
            f[l, z] = permuted[l, z]
    t = ints(2*left**-1*f*right)
    u, v = align(g, h, t)
    elapsed = perf_counter()-start
    start = perf_counter()
    for c, gram in ((a, g), (b, h)):
        ref, det = build.build(gc.tolist(), dc, c, spin, k)
        if det != 1 or not np.array_equal(gram, ref):
            raise ValueError('driver basis')
    return g, h, u, v, elapsed, perf_counter()-start


def generate(tables, target, n):
    target.mkdir()
    for k in (12, 13):
        gc, rows, cand = arrays(tables, k)
        dc = Disc(gc.tolist())
        start = perf_counter()
        pairs = list(match(rows, k, cand, 64))
        print('match', k, len(rows), len(pairs), perf_counter()-start)
        for idx in np.linspace(0, len(pairs)-1, n, dtype=int):
            pair = pairs[idx]
            g, h, u, v, seconds, base = make(gc, dc, k, rows, cand, pair)
            name = target/f'{k}-{pair[0]:05d}'
            np.savetxt(str(name)+'.txt', np.vstack((g, u, h, v)), fmt='%d')
            print(json.dumps(dict(name=name.name, pair=pair, aligned=seconds, base=base)), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('tables', type=Path)
    ap.add_argument('target', type=Path)
    ap.add_argument('--n', type=int, default=6)
    opt = ap.parse_args()
    generate(opt.tables, opt.target, opt.n)
