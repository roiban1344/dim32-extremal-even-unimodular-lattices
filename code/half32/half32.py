"""Opt-in hooks for a private #68 worker copy. One state per frame."""
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path

import numpy as np

MODE = os.environ.get("HALF32_MODE", "all")
if MODE not in ("base", "labels", "half", "integer", "all"):
    raise ValueError("unknown HALF32_MODE")
CHECK = os.environ.get("HALF32_CHECK") == "1"


def expand(v, gram):
    return np.vstack((v, -v)), np.block([[gram, -gram], [-gram, gram]])


class State:
    """Labels always travel with their source Gram. No pointer or global cache."""
    def __init__(self, v, gram, labels):
        n = len(v)
        if (not 1 <= n <= 4096 or v.shape != (n, 32) or v.dtype != np.int64 or
                gram.shape != (n, n) or gram.dtype != np.int8 or
                labels.shape != (n,) or labels.dtype != np.uint64 or
                not labels.flags.c_contiguous or not labels.flags.aligned):
            raise ValueError("invalid half-frame data for native match")
        self.n = n
        self.labels = labels if MODE in ("labels", "all") else None
        self.compact = MODE in ("half", "all")
        if self.compact:
            self.v, self.gram = v, gram
        else:
            self.v, self.gram = expand(v, gram)

    def full(self):
        if self.compact:
            return expand(self.v, self.gram)
        return self.v, self.gram

    def unsigned(self):
        n = self.n
        return self.v[:n], np.ascontiguousarray(self.gram[:n, :n])


@lru_cache(maxsize=1)
def library():
    path = os.environ.get("HALF32_LIB", Path(__file__).with_name("libhalf32.so"))
    solve = ct.CDLL(str(path)).half32_solve
    matrix = np.ctypeslib.ndpointer(np.int64, ndim=2, flags=("C_CONTIGUOUS", "ALIGNED"))
    solve.argtypes = [ct.c_int] + [matrix] * 5
    solve.restype = ct.c_int
    return solve


def solve(p, h, b, gc):
    n = len(p)
    args = (p, h, b, gc)
    if n not in (19, 20) or any(m.shape != (n, n) or m.dtype != np.int64 for m in args):
        return None
    t = np.empty((n, n), dtype=np.int64)
    if library()(n, *(np.require(m, requirements=["C", "A"]) for m in args), t):
        return t
    return None


def bounded(m, limit):
    return m.dtype == np.int64 and m.min() >= -limit and m.max() <= limit


def integer_candidate(g, k, w, b, gc):
    # The largest input products are 32^2 * 64 * 2^14 * 128.
    if not (bounded(g, 16384) and bounded(k, 64) and bounded(w, 128)):
        return None
    kg = k.T @ g
    return solve(kg @ k, kg @ w.T, b, gc)
