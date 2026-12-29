"""Isometry from a frame's complement to its class representative by the first leaf of colour refinement on the
signed Gram of the +- minimal vectors (descent-cycles, 4th and 6th cycles). Falls back to qfisom when the leaf Grams
differ (refinement stuck on one big cell, about 2.5% of k=12 pairs) or the solved map is not an integral isometry."""
import hashlib, os, struct, subprocess, numpy as np
import frames
HERE = os.path.dirname(os.path.abspath(__file__)); LEAF = os.environ.get('LEAF', os.path.join(HERE, 'leafb'))


def leaf_order(A):
    A8 = np.ascontiguousarray(A, dtype=np.int8); n = len(A8)
    out = subprocess.run([LEAF], input=struct.pack('i', n) + A8.tobytes(), capture_output=True, check=True).stdout
    return np.argsort(np.frombuffer(out, dtype=np.int32), kind='stable')


class RepLeaf:
    """leaf data of a class representative GC (its own coordinates)"""

    def __init__(self, GC):
        GC = np.asarray(GC, dtype=np.int64); self.GC = GC
        s = str(frames.pari('Vec(apply(Vec,Vec(qfminim(%s,4,,2)[3])))' % str(frames.M(GC.tolist()))))
        import json
        V = np.array(json.loads(s), dtype=np.int64); V = np.vstack([V, -V]); A = V @ GC @ V.T
        o = leaf_order(A); self.V = V[o]; self.n = len(V)
        self.Ah = ahash(A[np.ix_(o, o)])   # the leaf Gram (~1100^2) only as a hash: a worker holds ~500 classes
        self._Hi = None

    @property
    def Hi(self):                          # qfisominit (~2 MB on the PARI heap) only when the leaf fails
        if self._Hi is None:
            self._Hi = frames.pari.qfisominit(frames.M(self.GC.tolist()))
        return self._Hi


def ahash(A):
    return hashlib.sha1(np.ascontiguousarray(A, dtype=np.int8).tobytes()).digest()


def isometry(R, G, Vc, A, K):
    """T (columns: the representative's basis in the frame complement's basis K) with T^t GCp T = GC.
    Vc, A: the complement's +- minimal vectors in L coordinates and their Gram (from frames.Scan)."""
    G = np.asarray(G, dtype=np.int64); GCp = K.T @ G @ K
    if len(Vc) == R.n:
        o = leaf_order(A)
        if ahash(A[np.ix_(o, o)]) == R.Ah:
            Y = np.rint(np.linalg.solve(GCp.astype(float), (K.T @ G @ Vc[o].T).astype(float))).T.astype(np.int64)
            if ahash(Y @ GCp @ Y.T) == R.Ah:
                # rows: Y X = R.V, consistent, Y of full column rank: normal equations (20x20) are exact
                Yf = Y.astype(float); X = np.linalg.solve(Yf.T @ Yf, Yf.T @ R.V.astype(float)); Xi = np.rint(X).astype(np.int64)
                if np.allclose(X, Xi) and np.array_equal(Y @ Xi, R.V):
                    T = np.rint(np.linalg.inv(Xi.T.astype(float))).astype(np.int64)
                    if np.array_equal(T.T @ GCp @ T, R.GC):
                        return T, 'leaf'
    S = frames.pari.qfisom(R.Hi, frames.M(GCp.tolist()))
    if not S:
        return None, 'none'
    S = frames.tonp(S, len(GCp), len(GCp))
    for T in (S, np.round(np.linalg.inv(S)).astype(np.int64)):
        if np.array_equal(T.T @ GCp @ T, R.GC):
            return T, 'qfisom'
    raise RuntimeError('isometry orientation')
