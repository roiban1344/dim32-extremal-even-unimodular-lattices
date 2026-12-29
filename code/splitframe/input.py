"""Construct a symplectic basis beginning with a frame, from a known frame."""
import json
from pathlib import Path
import sys

import numpy as np
import frames


def basis(g, e):
    if len(e)<12 or not np.array_equal(e @ g @ e.T, 8*np.eye(len(e), dtype=int)) or np.any((e-e[-1]) % 2):
        raise ValueError('frame')
    # First 11 differences, then the frame class. Complete 12 hyperbolic pairs.
    v = np.vstack(((e[:11]-e[11])//2, e[11])) % 2
    w = np.empty_like(v)
    z = np.eye(32, dtype=np.int64)
    for i in range(12):
        a = z @ g @ v[i] % 2
        j = np.flatnonzero(a)[0]
        w[i] = z[j].copy()
        # Keep the remaining search space orthogonal to v[0..i].
        z ^= a[:, None]*w[i]
    # Normalize the triangular pairing, leaving the prescribed v intact.
    for i in range(11, -1, -1):
        for j in range(i+1, 12):
            if w[i] @ g @ v[j] % 2:
                w[i] ^= w[j]
    for i in range(12):
        for j in range(i):
            if w[i] @ g @ w[j] % 2:
                w[i] ^= v[j]
        if w[i] @ g @ w[i] % 4:
            w[i] ^= v[i]
    z = np.eye(32, dtype=np.int64)
    z ^= ((z @ g @ v.T) % 2 @ w) % 2 ^ ((z @ g @ w.T) % 2 @ v) % 2
    left, right = [], []
    for _ in range(4):
        a = z[np.flatnonzero(z.any(axis=1))[0]].copy()
        b = z[np.flatnonzero(z @ g @ a % 2)[0]].copy()
        left.append(a)
        right.append(b)
        z ^= (z @ g @ a % 2)[:, None]*b ^ (z @ g @ b % 2)[:, None]*a
    result = np.vstack((v, left, w, right))
    if not np.array_equal(result @ g @ result.T % 2, np.roll(np.eye(32), 16, axis=1)):
        raise ValueError('bad symplectic basis')
    return result


def save(g, v, idx, dest):
    e = frames.Scan(g, v).frame(idx)
    b = basis(g, e)
    np.savetxt(dest, np.vstack([g, b]), fmt='%d')
    f = ((v @ g @ b.T) % 2) @ (1 << np.arange(32))
    for h in [0, 1]:
        mask = (f >> 11) % 2 == h
        counts = np.bincount(f[mask] % 4096)
        sizes = np.bincount(f[mask] % 16384)
        print(dest.name, h, mask.sum(), counts.max(), sizes.max(), np.maximum(0,sizes-15).sum(),
              np.maximum(0,counts-63).sum(), 'over127', (counts>127).sum())


if __name__ == '__main__':
    from math import comb
    walk, cache, dest = map(Path, sys.argv[1:])
    dest.mkdir()
    for i in range(8):
        g = np.loadtxt(walk/f'g{i}', dtype=np.int64)
        v = np.fromfile(walk/f'm{i}', np.int8).reshape(-1, 32).astype(np.int64)
        top = json.loads((walk/f'h{i}').read_text())['top']
        for k in [12, 13]:
            idx = next((x for x, m in top if m == comb(k, 2)), None)
            if idx is not None:
                save(g, v, idx, dest/f'g{i}-{k}')
    for i, row in enumerate((cache/'c.jsonl').read_text().splitlines()):
        d = json.loads(row)
        g = np.zeros((32, 32), np.int64)
        g[np.triu_indices(32)] = d['gram']
        g = g + np.triu(g, 1).T
        v = np.fromfile(cache/f'v{i}', np.int8).reshape(-1, 32).astype(np.int64)
        idx = next(x for x, m in d['top'] if m == 78)
        save(g, v, idx, dest/f'c{i:02}')
