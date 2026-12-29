"""既存ファイルを変更せず、このプロセス内でフレームの処理と同型判定を差し替える。"""
from pathlib import Path
import ctypes as ct
import hashlib
import os
import sys

HERE = Path(__file__).resolve().parent
DRIVER = HERE.parent / "descent-driver"
sys.path.insert(0, str(DRIVER))
for _d in ("half32", "frame32"):   # PR #68/#69 kernels
    sys.path.insert(1, str(HERE.parent / _d))
import numpy as np
import frames
import isoleaf
import half32

_lib = ct.CDLL(os.environ.get("FAST_FRAMES_LIB", str(HERE / "frames_fast.so")))
_ptr = lambda dtype: np.ctypeslib.ndpointer(dtype, flags="C_CONTIGUOUS")
_i, _b, _w, _u, _l = map(_ptr, (np.int32, np.int8, np.int16, np.uint32, np.uint64))
_lib.index32.argtypes = [ct.c_int, _b, _u, _i, _i]
_lib.index32.restype = None
_lib.pairs32.argtypes = [ct.c_int, ct.c_uint32, _u, _i, _i, _i]
_lib.perpendicular.argtypes = [ct.c_int, ct.c_int, _b, _w, _i]
_perp16 = getattr(_lib, "perpendicular16", None)
if _perp16 is not None:
    _perp16.argtypes = _lib.perpendicular.argtypes
_lib.signature.argtypes = [ct.c_int, _b, _i, _l]
_lib.match.argtypes = [ct.c_int, ct.c_int, _b, _l, _b, _l, _i, _i]
original_scan = frames.Scan
original_iso = isoleaf.isometry
# 本番での見張り: FAST_FRAMES_CHECK 回に1回、フレームと不変量を元の frames.Scan でも計算して突き合わせる（0 で無効）。
# descent-driver 側の定義が変わったときに、記録が黙ってずれるのを防ぐ。不一致なら止まる。
CHECK_EVERY = int(os.environ.get("FAST_FRAMES_CHECK", "50"))
_calls = 0


def signature(A):
    n = len(A)
    if A.shape != (n, n) or not 0 < n <= 4096:
        raise ValueError("unexpected Gram size")
    sig = np.empty((n, 3), np.int32)
    labels = np.empty(n, np.uint64)
    if _lib.signature(n, np.ascontiguousarray(A, dtype=np.int8), sig, labels):
        raise ValueError("invalid Gram")
    return sig, labels


class Scan:
    def __init__(self, G, V):
        self.G = np.asarray(G, dtype=np.int64)
        self.V = np.asarray(V, dtype=np.int64)
        n = len(V)
        if self.G.shape != (32, 32) or self.V.shape != (73440, 32):
            raise ValueError("expected rank 32 extremal input")
        self.v8 = np.ascontiguousarray(self.V, dtype=np.int8)
        if not np.array_equal(self.v8, self.V):
            raise ValueError("minimal vector outside int8")
        if _perp16 is not None:
            self.blocks = np.ascontiguousarray(self.v8.reshape(-1, 16, 16, 2).swapaxes(1, 2))
        self.bits = np.empty(n, np.uint32)
        self.head = np.empty(1 << 18, np.int32)
        self.next = np.empty(n, np.int32)
        self.pairs = np.empty((n, 2), np.int32)
        self.indices = np.empty(n, np.int32)
        _lib.index32(n, self.v8, self.bits, self.head, self.next)

    def frame(self, x):
        self._x = x
        n = _lib.pairs32(len(self.V), x, self.bits, self.head, self.next, self.pairs)
        i, j = self.pairs[:n].T
        a, b = self.V[i], self.V[j]
        ok = ((a @ self.G) * b).sum(1) == 0
        E = np.vstack((a[ok] + b[ok], a[ok] - b[ok]))
        E *= np.sign(E[np.arange(len(E)), (E != 0).argmax(1)])[:, None]
        # v8 で検査済みの 2 行の和差を符号正規化したので各座標は
        # [-256, 256] 内。256 を足した 2 バイトのビッグエンディアン表現
        # なら行全体のバイト順が元の符号付き辞書順と一致する。
        keys = (E + 256).astype(">u2", order="C").view("V64")
        rows = np.unique(keys).view(">u2").reshape(-1, 32)
        return rows.astype(np.int64) - 256

    def inv(self, E):
        global _calls
        _calls += 1
        out = self._inv(E)
        if CHECK_EVERY and (_calls - 1) % CHECK_EVERY == 0:
            if not hasattr(self, "_orig"):
                self._orig = original_scan(self.G, self.V)
            x = getattr(self, "_x", None)
            E0 = self._orig.frame(x) if x is not None else E
            ref = self._orig.inv(E0)
            if not (np.array_equal(E0, E) and ref == out and all(np.array_equal(a, b) for a, b in zip(self._orig.last, self.last))):
                raise RuntimeError("fast_frames differs from frames.Scan; stop and recheck budget10k against descent-driver")
        return out

    @property
    def last(self):
        state = self.prepared[1]
        return state.full() if isinstance(state, half32.State) else self.prepared

    def _inv(self, E):
        if E.ndim != 2 or E.shape[1] != 32:
            raise ValueError("expected frame vectors in 32 coordinates")
        eg = E @ self.G
        small = np.ascontiguousarray(eg, dtype=np.int16)
        if np.array_equal(eg, small):
            if _perp16 is not None:
                n = _perp16(len(self.V), len(E), self.blocks, small, self.indices)
                if n < 0:
                    raise ValueError("invalid block size")
            else:
                n = _lib.perpendicular(len(self.V), len(E), self.v8, small, self.indices)
            v = self.V[self.indices[:n]]
        else:
            v = self.V[(self.V @ eg.T == 0).all(1)]
        if not 0 < len(v) <= 4096:
            old = original_scan(self.G, self.V)
            inv = old.inv(E)
            self.prepared = old.last
            return inv
        vg = v @ self.G
        # 内積の絶対値和の上界が 2^24 以下なら float32 の各加算も正確。
        if np.max(np.abs(vg)) <= (1 << 24) // (128 * 32):
            A = vg.astype(np.float32) @ v.astype(np.float32).T
        else:
            A = vg @ v.T
        A = A.astype(np.int8)
        sig, labels = signature(A)
        if half32.MODE == "base":
            self.prepared = half32.expand(v, A)
        else:
            self.prepared = (v, half32.State(v, A, labels))
        ordered = list(map(tuple, sig.tolist())) * 2
        ordered.sort()
        return hashlib.sha1(repr(ordered).encode()).hexdigest()


def anchors(R):
    """代表から各直線を一度ずつ取り、色の出現数の少ない順に独立な行を選ぶ。"""
    V = R.V
    idx = np.where(V[np.arange(len(V)), (V != 0).argmax(1)] > 0)[0]
    if len(idx) * 2 != len(V) or not 0 < len(idx) <= 4096:
        return None
    # #50 stores only a hash of the signed Gram. Both versions keep V and GC.
    # Compute only the unsigned half once, without caching a dense Gram on R.
    W = V[idx]
    A = W @ R.GC @ W.T
    _, labels = signature(A)
    # その時点の色と、それまでに採ったベクトルへの内積列で
    # 候補数を計算する。直交していれば両方の符号が残る。
    n, dim = len(idx), V.shape[1]
    _, colors = np.unique(labels, return_inverse=True)
    colors = colors.ravel()
    oriented = np.zeros(n, dtype=np.int64)
    rows = []
    available = np.ones(n, bool)
    for _ in range(dim):
        freq = np.bincount(colors)[colors] * (1 + (oriented == 0))
        for i in np.argsort(freq, kind="stable"):
            if not available[i]:
                continue
            available[i] = False
            trial = rows + [i]
            if np.linalg.matrix_rank(W[trial]) == len(trial):
                rows.append(i)
                break
        else:
            return None
        x = A[:, i]
        oriented = np.where(oriented, oriented, np.sign(x))
        _, colors = np.unique(10 * colors + x * oriented, return_inverse=True)
    return (np.ascontiguousarray(A[np.ix_(rows, rows)], np.int8),
            labels[rows], W[rows])


def isometry(R, G, Vc, A, K):
    """候補の失敗時は従来の leaf と qfisom に戻す。"""
    result = _isometry(R, G, Vc, A, K)
    if half32.CHECK and isinstance(A, half32.State):
        ref = _isometry(R, G, *A.full(), K)
        if result[1] != ref[1] or not np.array_equal(result[0], ref[0]):
            raise ValueError("half32 isometry mismatch")
    return result


def _isometry(R, G, Vc, A, K):
    state = A if isinstance(A, half32.State) else None
    n = state.n if state else len(Vc) // 2
    if not hasattr(R, "_anchors"):
        R._anchors = anchors(R)
    valid = state is not None or (len(Vc) == 2*n and A.shape == (2*n, 2*n))
    if R._anchors is not None and len(R.V) == 2*n and valid:
        target, colors, B = R._anchors
        dim = len(B)
        if state:
            Vc, gram = state.unsigned()
            labels = state.labels if state.labels is not None else signature(gram)[1]
        else:
            gram = np.ascontiguousarray(A[:n, :n], dtype=np.int8)
            _, labels = signature(gram)
        choice = np.empty(dim, np.int32)
        cursor = np.zeros(dim + 1, dtype=np.int32)
        P = None
        for _ in range(16):
            if not 1 <= dim <= 32 or not _lib.match(n, dim, gram, labels, target, colors, choice, cursor):
                break
            W = Vc[choice // 2] * (1 - 2 * (choice & 1))[:, None]
            if state and half32.MODE in ("integer", "all"):
                T = half32.integer_candidate(G, K, W, B, R.GC)
                if T is not None:
                    return T, "anchors"
            # Retry this same choice on any modular miss.
            if P is None:
                P = K.T @ G @ K
            try:
                Y = np.linalg.solve(P, K.T @ G @ W.T)
                X = np.linalg.solve(B, Y.T).T
                if np.isfinite(X).all() and np.max(np.abs(X)) < 2**40 and np.max(np.abs(X-np.rint(X))) < 1e-4:
                    T = np.rint(X).astype(np.int64)
                    # 候補生成だけに浮動小数を使う。積・行列式は任意精度で確認。
                    M = K.astype(object) @ T
                    if (np.array_equal(M.T @ G @ M, R.GC)
                            and abs(int(frames.pari.matdet(frames.M(T)))) == 1):
                        return T, "anchors"
            except np.linalg.LinAlgError:
                pass
    if state:
        Vc, A = state.full()
    return original_iso(R, G, Vc, A, K)


def install():
    frames.Scan = Scan
    isoleaf.isometry = isometry
