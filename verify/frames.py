#!/usr/bin/env python3
"""frames.py: the frame distribution a_1, ..., a_(k_max) of an extremal even unimodular lattice of dimension 32, in Python
with NumPy. The same method and output as frames.c (see the comment at its top), so no C compiler is needed.

    python3 verify/frames.py [THREADS] < GRAMS

THREADS is accepted and ignored, so that kit.py --frames verify/frames.py works as with frames.c.

Input: one or more Gram matrices, each as 1024 integers (32 rows of 32), in a reduced basis (identify.py reduces any
basis first). Output: one line per matrix, {"n4":73440,"a":[a_1,...,a_(k_max)]} or {"error":"..."}.

Method (as frames.c). The 73,440 vectors x of norm 4 up to sign are found by a Fincke-Pohst search; every candidate is
checked with the exact integer norm x^T G x. A class c of L/2L holding k pairs of orthogonal vectors of norm 8 holds
exactly k(k-1)/2 unordered pairs {x, y} of orthogonal vectors of norm 4 with x + y in c, and the class of x + y is the
XOR of the coordinate parities of x and y. The parity masks are mapped by a fixed invertible linear map T of
GF(2)^32 (so T c = T m_x ^ T m_y), and the vectors are grouped by the top 10 bits of T m; the pairs
of the groups g and g ^ t give the classes whose top 10 bits are t, which are counted with 2^22 counters, for t = 0, ...,
1023 in turn. Inner products x^T (G y) are computed in float32 from integer vectors whose entries are small enough that every
partial sum is an integer below 2^24 (checked), so they are exact. Then a_1 = 2,422,418,400 - sum_(k >= 2) k a_k.
About 2 minutes (105-160 s) and at most 0.9 GB of memory per matrix on one core of a 2.8 GHz Xeon."""
import json
import math
import sys

import numpy as np

N = 32
NORM4 = 73440
NORM8_PAIRS = 2422418400
TOP = 10
CHUNK = 1 << 15


def norm4_vectors(G):
    """the vectors x (integer coordinates) with x^T G x = 4, one of each pair +-x, as an array; or an error string.
    Fincke-Pohst, breadth first: all partial vectors of one level at once, in chunks to bound the memory."""
    A = np.array(G, dtype=float)
    try:
        R = np.linalg.cholesky(A).T                     # G = R^T R, R upper triangular
    except np.linalg.LinAlgError:
        return "not positive definite"
    q = np.empty((N, N))                                # q[i][i] = r_ii^2, q[i][j] = r_ij / r_ii (j > i)
    for i in range(N):
        q[i, i] = R[i, i] ** 2
        q[i, i + 1:] = R[i, i + 1:] / R[i, i]
    found = []

    def level(i, X, sig, rest):                         # coordinates above i fixed; sig[:, j] = sum_(l > i) q_jl x_l
        c = -sig[:, i]
        r = np.sqrt(np.maximum(rest, 0) / q[i, i])
        lo = np.ceil(c - r - 1e-9).astype(np.int64)
        cnt = np.maximum(np.floor(c + r + 1e-9).astype(np.int64) - lo + 1, 0)
        idx = np.repeat(np.arange(len(lo)), cnt)
        v = lo[idx] + np.arange(len(idx)) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        left = rest[idx] - q[i, i] * (v - c[idx]) ** 2
        ok = left >= -1e-6
        idx, v, left = idx[ok], v[ok], left[ok]
        X = X[idx]
        X[:, i] = v
        if i == 0:
            found.append(X)
            return
        sig = sig[idx]
        sig[:, :i] += np.outer(v, q[:i, i])
        for s in range(0, len(X), CHUNK):
            level(i - 1, X[s:s + CHUNK], sig[s:s + CHUNK], left[s:s + CHUNK])

    level(N - 1, np.zeros((1, N), dtype=np.int64), np.zeros((1, N)), np.array([4 + 1e-6]))
    X = np.concatenate(found)
    Gi = np.array(G, dtype=np.int64)
    norm = np.einsum("ij,jk,ik->i", X, Gi, X)          # exact; the search may also return a few above 4
    if ((norm > 0) & (norm < 4)).any():
        return "a nonzero vector of norm below 4: not extremal"
    X = X[norm == 4]
    last = X[np.arange(len(X)), N - 1 - np.argmax(X[:, ::-1] != 0, axis=1)]
    return X[last > 0]                                  # one of each pair +-x: the last nonzero coordinate positive


def parity(x):
    for s in (16, 8, 4, 2, 1):
        x = x ^ (x >> np.uint32(s))
    return x & np.uint32(1)


def mixing_rows():
    """32 rows of a fixed invertible 32 x 32 matrix over GF(2), as integers"""
    rng, rows = np.random.default_rng(32), []
    while True:
        rows = [int(r) for r in rng.integers(0, 1 << 32, size=N, dtype=np.uint64)]
        basis = {}                                      # Gaussian elimination: rank 32?
        for r in rows:
            while r:
                h = r.bit_length() - 1
                if h not in basis:
                    basis[h] = r
                    break
                r ^= basis[h]
        if len(basis) == N:
            return rows


MIX = mixing_rows()


def mix(mask):
    """T m for the matrix T of MIX. Linear, so T(m ^ m') = T m ^ T m', and invertible, so T c determines the class c."""
    out = np.zeros_like(mask)
    for b, r in enumerate(MIX):
        out |= parity(mask & np.uint32(r)) << np.uint32(b)
    return out


def frame_distribution(G):
    X = norm4_vectors(G)
    if isinstance(X, str):
        return {"error": X}
    if len(X) != NORM4:
        return {"error": f"{2 * len(X)} vectors of norm 4, not 146880: not extremal, or the basis is not reduced"}
    if len(np.unique(X, axis=0)) != NORM4:
        return {"error": "repeated vector of norm 4"}
    weights = (1 << np.arange(N, dtype=np.uint64))
    mask = ((X & 1).astype(np.uint64) * weights).sum(axis=1).astype(np.uint32)
    mask = mix(mask)                                    # an invertible linear map of GF(2)^32: spreads the groups evenly
    top = (mask >> np.uint32(N - TOP)).astype(np.int64)
    low = (mask & np.uint32((1 << (N - TOP)) - 1)).astype(np.int64)
    order = np.argsort(top, kind="stable")
    X, top, low = X[order], top[order], low[order]
    start = np.searchsorted(top, np.arange((1 << TOP) + 1))
    size = int(np.diff(start).max())
    groups = 1 << TOP
    Y = X @ np.array(G, dtype=np.int64)
    # float32 products are exact when every partial sum is an integer below 2^24
    if int(np.abs(X).max()) * int(np.abs(Y).max()) * N >= 1 << 24:
        return {"error": "entry out of range (basis too far from reduced)"}
    # padded tensors: group g in A3[g] (vectors x) and B3[g] (vectors G x); padding is NaN, so it is never "orthogonal"
    A3 = np.full((groups, size, N), np.nan, dtype=np.float32)
    B3 = np.full((groups, size, N), np.nan, dtype=np.float32)
    L = np.zeros(groups * size, dtype=np.uint32)        # low bits of T m, at the flat position g * size + i
    for g in range(groups):
        n = start[g + 1] - start[g]
        A3[g, :n] = X[start[g]:start[g + 1]]
        B3[g, :n] = Y[start[g]:start[g + 1]]
        L[g * size:g * size + n] = low[start[g]:start[g + 1]]
    upper = np.triu(np.ones((size, size), dtype=bool), 1)
    hist = {}                                           # count k(k-1)/2 -> number of classes with that count
    for t in range(groups):
        partner = np.arange(groups) ^ t
        zero = np.matmul(A3, B3[partner].transpose(0, 2, 1)) == 0   # x_i . y_j = 0, x_i in group g, y_j in g ^ t
        if t == 0:
            zero &= upper                                # pairs inside a group: i < j
        f = np.flatnonzero(zero)                         # f = (g * size + i) * size + j
        row, j = np.divmod(f, size)
        col = (row // size ^ t) * size + j               # flat position of y_j
        counts = np.bincount(L[row] ^ L[col], minlength=1 << (N - TOP))
        if t:
            counts //= 2                                 # the pair {x, y} was seen from both groups
        values, number = np.unique(counts[counts > 0], return_counts=True)
        for v, n in zip(values.tolist(), number.tolist()):
            hist[v] = hist.get(v, 0) + n
    a = {}
    for v, n in hist.items():
        k = (1 + math.isqrt(1 + 8 * v)) // 2
        if k * (k - 1) // 2 != v:
            return {"error": f"a class with {v} orthogonal pairs, not of the form k(k-1)/2"}
        a[k] = n
    a[1] = NORM8_PAIRS - sum(k * n for k, n in a.items())
    if a[1] < 0:
        return {"error": "negative a_1"}
    return {"n4": NORM4, "a": [a.get(k, 0) for k in range(1, max(a) + 1)]}


def main():
    nums = [int(t) for t in sys.stdin.read().split()]
    if len(nums) % (N * N):
        print(json.dumps({"error": "the input is not a whole number of 32 x 32 matrices"}))
        return 1
    status = 0
    for s in range(0, len(nums), N * N):
        G = [nums[s + N * i:s + N * i + N] for i in range(N)]
        r = frame_distribution(G)
        status |= "error" in r
        print(json.dumps(r, separators=(",", ":")), flush=True)
    return status


if __name__ == "__main__":
    sys.exit(main())
