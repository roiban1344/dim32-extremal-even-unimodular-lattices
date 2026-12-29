"""Canonical glue key of a k=12 frame whose complement is isometric to a tabulated class (tables12.py output).
key = (t0, sorted candidate positions) with t0 the O(C)-orbit representative of t = phi(class of 2 rho_i), minimised
over all g in O(C) with g(t) = t0. It equals the orb12 orbit representative (sorted sel) of the same glue."""
import json, os, numpy as np
import frame32
import frames, isoleaf
from disc import Disc


class Class12:
    k = 12

    def __init__(self, tab):
        self.GC = np.load(os.path.join(tab, 'GC.npy'), allow_pickle=True).astype(np.int64)
        self.DC = Disc(self.GC.tolist()); info = json.load(open(os.path.join(tab, 'info.json')))
        self.inv = info['inv']; self.H = info['H']
        mC = np.fromfile(os.path.join(tab, 'mC.bin'), dtype=np.int16)
        # a frame whose t class holds a norm-2 vector (mC = 8) extends to a 13-frame: never maximal, never enumerated at k=12
        self.t0s = [t for t, _ in info['orbits'] if mC[t] > 8]
        self.U = np.load(os.path.join(tab, 'usub.npy'))
        self.h = dict(np.load(os.path.join(tab, 'hrep.npz')))
        self.gp = {t: np.memmap(os.path.join(tab, f'gperm_{t}.bin'), dtype=np.uint16, mode='r').reshape(-1, len(np.fromfile(os.path.join(tab, f'cand_{t}.bin'), dtype=np.int32))) for t in self.t0s}
        self.ui = {int(u): i for i, u in enumerate(self.U)}
        self.cand = {t: np.fromfile(os.path.join(tab, f'cand_{t}.bin'), dtype=np.int32) for t in self.t0s}
        self.pos = {}
        for t in self.t0s:
            p = np.full(len(self.U), -1, dtype=np.int32)
            for i, c in enumerate(self.cand[t]):
                p[self.ui[int(c)]] = i; p[self.ui[self.add(int(c), t)]] = i     # c and c+t = -c are one class
            self.pos[t] = p
        self._Hi = None
        self.tab = tab

    def add(self, x, y):
        H = self.H; return ((x & ~H) + (y & ~H)) ^ ((x ^ y) & H)

    def key_of_row(self, t, sel):
        return (int(t),) + tuple(sorted(int(s) for s in sel))

    @property
    def Hi(self):                          # qfisominit only for the rep(last=None) path
        if self._Hi is None:
            self._Hi = frames.pari.qfisominit(frames.M(self.GC.tolist()))
        return self._Hi

    def rep(self, G, E, K, last=None, *, right=None):
        if last is not None:
            if not hasattr(self, 'RL'):
                self.RL = isoleaf.RepLeaf(self.GC)
            T, how = isoleaf.isometry(self.RL, G, last[0], last[1], K)
            self.how = how
            if T is None:
                return None
        else:
            GCp = K.T @ np.asarray(G, dtype=np.int64) @ K
            S = frames.pari.qfisom(self.Hi, frames.M(GCp.tolist()))
            if not S:
                return None
            S = frames.tonp(S, 20, 20)
            for T in (S, np.round(np.linalg.inv(S)).astype(np.int64)):
                if (T.T @ GCp @ T == self.GC).all():
                    break
            else:
                raise RuntimeError('isometry orientation')
        imgs, s = frame32.images(G, E, K @ T, self.DC, right)
        t = self.add(int(imgs[0]), int(imgs[0]))
        ii = np.array([self.ui[int(x)] for x in imgs])
        best = None
        for t0 in self.t0s:
            h = self.h.get('%d>%d' % (t, t0))
            if h is None:
                continue
            P = self.pos[t0][h[ii]]; assert (P >= 0).all()
            A = np.sort(self.gp[t0][:, P].astype(np.int32), axis=1)
            r = (t0,) + tuple(int(v) for v in A[np.lexsort(A.T[::-1])[0]])
            best = r if best is None or r < best else best
        return best
