"""Frames (sqrt2 D_k sublattices) of an extremal L, their complements, complement invariants and glue images."""
import json, os, subprocess, hashlib, tempfile, numpy as np, cypari2
pari = cypari2.Pari()
from pmat import pmat
HERE = os.path.dirname(os.path.abspath(__file__))
FPTOP = os.environ.get('FPTOP', os.path.join(HERE, 'fptop66'))   # fptop.c built with -DTOPM=66 (fallback: uint16 counts)
FP32 = os.environ.get('FP32') or next(os.path.join(HERE, b) for b in ('fpwalsh8', 'fpwalsh', 'fp2all', 'fp32v3', 'fp32v2') if os.path.exists(os.path.join(HERE, b)) or b == 'fp32v2')   # fastest built; all give the same output


def M(A):
    A = [[int(x) for x in r] for r in A]
    return pmat(len(A), len(A[0]), [x for r in A for x in r], pari)


def tonp(P, r, c):
    return np.array([[int(P[i, j]) for j in range(c)] for i in range(r)], dtype=np.int64)


class ScanError(subprocess.CalledProcessError):
    """both full scans failed; the message keeps every scanner's exit status (negative: killed by a signal) and stderr"""
    def __init__(self, tries):
        super().__init__(tries[-1][1], tries[-1][0]); self.tries = tries

    def __str__(self):
        return '; '.join('%s exit %d: %s' % t for t in self.tries)


def scan(G):
    """full scan: minimal vectors (73,440 lines as int8 rows) and top classes [(class, pairs)] with pairs >= 66.
    fp32v2 first (fast; its uint8 counters overflow only for very large Aut, where it exits 2), fptop otherwise."""
    G = np.asarray(G, dtype=np.int64)
    s = '\n'.join(' '.join(map(str, r)) for r in G)
    with tempfile.NamedTemporaryFile(suffix='.bin') as tf:
        env = dict(os.environ, MINOUT=tf.name, TOPMIN='66', OMP_NUM_THREADS=os.environ.get('OMP_NUM_THREADS', '1'))
        p = subprocess.run([FP32, '1'], input=s, capture_output=True, text=True, env=env) if os.path.exists(FP32) else None
        if p is None or p.returncode != 0:
            tries = [(os.path.basename(FP32), p.returncode, p.stderr.strip()[-200:])] if p is not None else []
            p = subprocess.run([FPTOP, '1'], input=s, capture_output=True, text=True, env=env)
            if p.returncode != 0:
                raise ScanError(tries + [(os.path.basename(FPTOP), p.returncode, p.stderr.strip()[-200:])])
        d = json.loads(p.stdout)
        V = np.fromfile(tf.name, dtype=np.int8).reshape(-1, 32).astype(np.int64)
    return d, V


def kof(m):
    return int(round((1 + (1 + 8 * m) ** 0.5) / 2))


def frame_vectors(G, V, x):
    """the k frame vectors (norm 8, up to sign) in the class x of L/2L"""
    G = np.asarray(G, dtype=np.int64)
    bits = (V & 1) @ (1 << np.arange(32, dtype=np.int64)); idx = {int(b): i for i, b in enumerate(bits)}
    Es = set()
    for i, b in enumerate(bits):
        j = idx.get(int(b) ^ x)
        if j is None or j < i:
            continue
        v, w = V[i], V[j]
        if v @ G @ w == 0:
            for e in (v + w, v - w):
                e = tuple(e if next(t for t in e if t) > 0 else -e); Es.add(e)
    return np.array(sorted(Es), dtype=np.int64)


def complement(G, E):
    """basis K (32 x (32-k), L coords) of the orthogonal complement of the frame"""
    G = np.asarray(G, dtype=np.int64); k = len(E)
    Kp = pari.matkerint(M((E @ G).tolist()))
    return tonp(Kp, 32, 32 - k)


def comp_inv(GC):
    """isometry invariant of the complement: sorted (deg1, deg2, triangles) over its +-minimal vectors"""
    g = np.asarray(GC, dtype=np.int64)
    s = str(pari('Vec(apply(Vec,Vec(qfminim(%s,4,,2)[3])))' % str(M(g.tolist()))))
    V = np.array(json.loads(s), dtype=np.int64); V = np.vstack([V, -V]); A = V @ g @ V.T
    A2 = (A == 2).astype(np.float32); A1 = (A == 1).astype(np.float32)
    tri = ((A2 @ A2) * A2).sum(1).astype(np.int64)
    sig = sorted(zip(A1.sum(1).astype(np.int64).tolist(), A2.sum(1).astype(np.int64).tolist(), tri.tolist()))
    return hashlib.sha1(repr(sig).encode()).hexdigest()


def Dk_basis(k):
    B = np.zeros((k, k), dtype=np.int64)
    for j in range(k - 1):
        B[j, j] = 1; B[j + 1, j] = -1
    B[:, k - 1] = 0; B[k - 2, k - 1] = 1; B[k - 1, k - 1] = 1
    return B


def glue_images(G, E, K, DC, T=None):
    """A_C classes (Disc indices) of rho_1..rho_k and rho_s for the frame E with complement basis K.
    With T (Tt GC T = GC_rep, T integral), the classes are given in the representative's discriminant group DC."""
    G = np.asarray(G, dtype=np.int64); k = len(E); B = Dk_basis(k)
    Rb = (E.T @ B); assert (Rb % 2 == 0).all(); Rb //= 2           # R basis sqrt2 v_j in L coords
    A = Rb.T @ G
    # integral right inverse X (A X = I): mathnf(A~, 1) gives U with A~... use HNF of A as rows: A U = [0 | H]
    HU = pari.mathnf(M(A.tolist()), 1); U = tonp(HU[1], 32, 32); Hh = tonp(HU[0], k, k)
    AU = A @ U; Hi = np.round(np.linalg.inv(Hh.astype(float))).astype(np.int64)
    assert (Hh @ Hi == np.eye(k, dtype=np.int64)).all() and (AU[:, 32 - k:] == Hh).all()
    X = U[:, 32 - k:] @ Hi; assert (A @ X == np.eye(k, dtype=np.int64)).all()
    KG = K.T @ G
    def img(w):
        l = X @ np.array(w, dtype=np.int64)
        u = KG @ l
        if T is not None:
            u = T.T @ u
        return DC.index(DC.coords(u.tolist()))
    imgs = [img(B[i, :]) for i in range(k)]
    sw = B.sum(0)                                                  # 2 * dual coords of rho_s
    # rho_s has half-integral dual coords: solve with 2*rho_s and divide is not possible; use l with A l = sw/2 mod 1
    # instead: rho_s = (sum eps)/ (2 sqrt2); its dual coords (1/2) sum_i B[i, j] are integers (each column of B sums to 0 or 2)
    assert (sw % 2 == 0).all()
    return imgs, img(sw // 2)


class Scan:
    """per-lattice helper: all frames and complement invariants from the minimal vectors, without PARI"""

    def __init__(self, G, V):
        self.G = np.asarray(G, dtype=np.int64); self.V = V
        self.bits = (V & 1) @ (1 << np.arange(32, dtype=np.int64))
        self.order = np.argsort(self.bits); self.sb = self.bits[self.order]
        self.Vf = V.astype(np.float32); self.Gf = self.G.astype(np.float32)
        # 照合にも使う。各積と途中和がすべて正確なときだけ単精度を使う。
        if (V.dtype == np.int64 and V.min() >= -128 and V.max() <= 127
                and self.G.min() >= -4096 and self.G.max() <= 4096):
            self.VGf = self.Vf @ self.Gf
        else:
            self.VGf = (V @ self.G).astype(np.float32)

    def frame(self, x):
        j = np.searchsorted(self.sb, self.bits ^ x)
        j = np.minimum(j, len(self.sb) - 1); ok = self.sb[j] == (self.bits ^ x)
        i = np.nonzero(ok)[0]; jj = self.order[j[ok]]
        keep = i < jj; i, jj = i[keep], jj[keep]
        orth = ((self.V[i] @ self.G) * self.V[jj]).sum(1) == 0; i, jj = i[orth], jj[orth]
        E = np.vstack([self.V[i] + self.V[jj], self.V[i] - self.V[jj]])
        sgn = np.sign(E[np.arange(len(E)), (E != 0).argmax(1)]); E = E * sgn[:, None]
        E = np.unique(E, axis=0)
        return E

    def inv(self, E):
        """same value as comp_inv(Gram of the complement): signature over +- norm-4 vectors orthogonal to the frame.
        Leaves self.last = (+- vectors, their Gram as int8) for isoleaf."""
        m = (np.abs(self.VGf @ E.T.astype(np.float32)) < 0.5).all(1); Vc = self.Vf[m]
        A = np.rint((Vc @ self.Gf) @ Vc.T)            # one of each +- pair; the +- doubled Gram is [[A,-A],[-A,A]]
        Vi = self.V[m]; Ai = A.astype(np.int8); self.last = (np.vstack([Vi, -Vi]), np.block([[Ai, -Ai], [-Ai, Ai]]))
        P2 = (A == 2).astype(np.float32); N2 = (A == -2).astype(np.float32)
        P1 = (A == 1).astype(np.float32); N1 = (A == -1).astype(np.float32)
        Q = P2 + N2; R = P2 - N2                           # (Q^2 o Q + R^2 o R) = 2 ((P^2+N^2) o P + (PN+NP) o N)
        tri = (np.rint(((Q @ Q) * Q).sum(1) + ((R @ R) * R).sum(1)).astype(np.int64)) // 2
        d1 = (P1.sum(1) + N1.sum(1)).astype(np.int64); d2 = (P2.sum(1) + N2.sum(1)).astype(np.int64)
        sig = sorted(list(zip(d1.tolist(), d2.tolist(), tri.tolist())) * 2)
        return hashlib.sha1(repr(sig).encode()).hexdigest()
