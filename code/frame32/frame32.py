"""Experimental integer splitting and glue coordinates for 12/13-frames."""
import ctypes as ct
from functools import lru_cache
import os
from pathlib import Path

import numpy as np
import frames


@lru_cache(maxsize=1)
def _kernel():
    path = os.environ.get("FRAME32_LIB", Path(__file__).with_name("libframe32.so"))
    fn = ct.CDLL(str(path)).frame32_split
    matrix = np.ctypeslib.ndpointer(dtype=np.int64, ndim=2, flags="C_CONTIGUOUS")
    fn.argtypes = [ct.c_int, matrix, matrix]
    fn.restype = ct.c_int
    return fn


def split(g, e):
    """Return (K, X) with [X K] unimodular and A [X K] = [I 0], or None.

    Inputs are the same integer Gram and frame rows as in frames.complement.
    A = (E.T @ Dk_basis(k) / 2).T @ G. Use K only for a tabulated class.
    """
    g, e = np.asarray(g), np.asarray(e)
    if e.ndim != 2:
        return None
    k = len(e)
    if (k not in (12, 13) or g.shape != (32, 32) or e.shape != (k, 32)
            or g.dtype != np.int64 or e.dtype != np.int64):
        return None
    if g.min() < -16384 or g.max() > 16384 or e.min() < -1024 or e.max() > 1024:
        return None
    if not np.array_equal(e @ g @ e.T, 8 * np.eye(k, dtype=np.int64)):
        return None
    twice = frames.Dk_basis(k).T @ e
    if (twice & 1).any():
        return None
    a = np.ascontiguousarray((twice // 2) @ g)
    u = np.empty((32, 32), dtype=np.int64)
    if _kernel()(k, a, u) != 0:
        return None
    # Keep inputs small for the downstream isometry solver.
    if u.min() < -64 or u.max() > 64 or not np.array_equal(a @ u, np.eye(k, 32, dtype=np.int64)):
        return None
    return u[:, k:], u[:, :k]


def images(g, e, embedding, dc, right):
    """Use a right inverse from split(g, e) and the matched representative basis."""
    if right is None or not dc.d or any(q <= 0 or 8 % q for q in dc.d):
        return frames.glue_images(g, e, embedding, dc)
    # Work in Z/8. Reduce object-typed Smith coefficients before narrowing.
    k = len(e)
    b = frames.Dk_basis(k)
    weights = np.vstack((b, b.sum(axis=0) // 2))
    u = np.asarray(dc.U[dc.idx, :] % 8, dtype=np.int64)
    z = u @ (embedding.T % 8) @ (g % 8) @ (right % 8) @ weights.T
    out = np.zeros(k+1, dtype=np.int64)
    for row, q in zip(z, dc.d):
        out = out * q + row % q
    return out[:-1].tolist(), int(out[-1])


def representative(c, g, e, last):
    """Opt-in hook for the registered branch of drive.run only."""
    result = split(g, e)
    if result is not None:
        kernel, right = result
        try:
            key = c.rep(g, e, kernel, last, right=right)
        except (np.linalg.LinAlgError, RuntimeError, OverflowError):
            key = None
        if key is not None:
            if os.environ.get("FRAME32_CHECK") == "1":
                ref = c.rep(g, e, frames.complement(g, e), last)
                if key != ref:
                    raise ValueError("frame32 canonical key mismatch")
            return key
    if os.environ.get("FRAME32_CHECK") == "1":
        raise ValueError("unexpected frame32 fallback")
    return c.rep(g, e, frames.complement(g, e), last)
