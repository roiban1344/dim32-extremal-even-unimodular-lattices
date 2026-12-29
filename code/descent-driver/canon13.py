"""Canonical glue-orbit representative of a k=13 frame whose complement is isometric to a tabulated class
(tables from the k13-complements/orbit setup: cand.bin, gperm.bin, s1_GC.npy, in TABLES dir)."""
import os, sys, numpy as np
import frame32
import frames, isoleaf
TAB = os.environ.get('TABLES', 'tables13/2')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from disc import Disc


class Class13:
    def __init__(self, tab=TAB):
        gp = os.path.join(tab, 'GC.npy')
        self.GC = np.load(gp if os.path.exists(gp) else os.path.join(tab, 's1_GC.npy'), allow_pickle=True).astype(np.int64)
        self.DC = Disc(self.GC.tolist())
        self.cand = np.fromfile(os.path.join(tab, 'cand.bin'), dtype=np.int32)
        self.pos = {int(c): i for i, c in enumerate(self.cand)}
        self.perm = np.memmap(os.path.join(tab, 'gperm.bin'), dtype=np.uint16, mode='r').reshape(-1, len(self.cand))   # shared by all workers on a VM
        self.inv = frames.comp_inv(self.GC)
        self._Hi = None

    @staticmethod
    def nrm(x):
        return x if (x >> 12) == 2 else ((((x >> 12) + 4) & 7) << 12) | (x & 0xfff)

    @property
    def Hi(self):                          # qfisominit only for the rep(last=None) path
        if self._Hi is None:
            self._Hi = frames.pari.qfisominit(frames.M(self.GC.tolist()))
        return self._Hi

    def rep(self, G, E, K, last=None, *, right=None):
        """canonical sorted candidate tuple of this frame's glue, or None if the complement is not this class"""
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
            S = frames.tonp(S, 19, 19)
            for T in (S, np.round(np.linalg.inv(S)).astype(np.int64)):
                if (T.T @ GCp @ T == self.GC).all():
                    break
            else:
                raise RuntimeError('isometry orientation')
        imgs, s = frame32.images(G, E, K @ T, self.DC, right)
        P = [self.pos[self.nrm(int(x))] for x in imgs]
        A = np.sort(self.perm[:, P].astype(np.int32), axis=1)
        i = np.lexsort(A.T[::-1])[0]
        return tuple(int(t) for t in A[i])
