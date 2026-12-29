"""Glue a 32-dimensional lattice from a 21-dimensional Gram and 12 binary words."""
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent


def bits(x):
    assert 0 <= x < (1 << 21)
    return [(x >> j) & 1 for j in range(21)]


def build(data, detail=False):
    a = np.kron(np.eye(7, dtype=object), [[2,-1,0],[-1,2,-1],[0,-1,2]])
    R = 8*np.eye(21, dtype=object)
    for j, digits in data["columns"].items():
        R[:, int(j)] = list(map(int, digits))
    assert not np.tril(R, -1).any() and R.diagonal().prod() == 8**21 // 4096
    sub = np.rint(8*np.linalg.inv(R.astype(float))).astype(int).astype(object)
    assert np.array_equal(R@sub, 8*np.eye(21, dtype=int))
    h = R.T@a@R
    assert not (h % 32).any()
    h //= 32
    d = np.rint(2*np.linalg.inv(h.astype(float))).astype(int).astype(object)
    # Floating point only proposes the inverse.
    assert np.array_equal(h@d, 2*np.eye(21, dtype=int))
    assert not any(h.diagonal() % 2)
    b = np.array(bits(data['b']), dtype=object)
    w = np.array([bits(x) for x in data['words']], dtype=object)
    r = np.eye(11, dtype=object) + w@d@w.T
    assert not (r % 2).any() and not (r.diagonal() % 4).any()
    g = np.block([[r//2, w], [w.T, h]])
    u = np.column_stack((2*np.eye(11, dtype=object), -w@d))
    assert np.array_equal(u@g@u.T, 2*np.eye(11, dtype=int))
    tail = d@(b-w.sum(0))
    assert not (tail % 2).any()
    y = np.r_[np.ones(11, dtype=object), tail//2]
    if (y@g@y) % 8:
        y += 2*u[0]
    assert y@g@y % 8 == 0
    f = g@y % 2
    assert (u@f % 2 == 1).all()
    j = np.flatnonzero(f)[0]
    K = np.eye(32, dtype=object)
    K[j] = -f
    K[j, j] = 2
    c = y.copy()
    c[j] = (f@y)//2
    assert np.array_equal(K@c, y)
    B = 2*K
    B[:, np.flatnonzero(c % 2)[0]] = K@(c % 2)
    A = B.T@g@B
    assert not (A % 4).any() and not (A.diagonal() % 8).any()
    if detail:
        return A//4, B, f, d, w, h
    return A//4, B


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('assertions disabled')
    A, _ = build(json.loads((HERE/'construction.json').read_text()))
    if sys.argv[1:] == ['--verify']:
        from check import DATA, unpack
        rows = (DATA/'cleanup/candidates.jsonl').read_text().splitlines()
        G = unpack(json.loads(rows[0])['gram'])
        T = np.array(json.loads((HERE/'isometry.json').read_text()), dtype=object)
        assert np.array_equal(T.T@G@T, A)
        print('T^t G T = A')
    else:
        for row in A:
            print(*row)
