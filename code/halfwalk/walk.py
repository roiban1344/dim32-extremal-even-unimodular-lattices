"""Experiment only. Use t1walk's original decision on any inconclusive probe."""
from pathlib import Path
import contextlib
import hashlib
import random
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'cleanup'))
with contextlib.redirect_stdout(sys.stderr):
    import t1walk as old
nb = old.nb
if hashlib.sha256(Path(nb.__file__).read_bytes()).hexdigest() != '953c3ec5b30a961cb694f8cc21932d3b39d7e07886049288d04df1cb4d6b1d5e':
    raise ValueError('review nb before use')
pari = nb.pari
eye = np.eye(32,dtype=np.int64)
BIN = Path(old.BIN)


def proposals(G,rng):
    vs, bits = [], []
    while len(vs)<16:
        v = np.array([rng.randrange(2) for _ in range(32)],dtype=np.int64)
        if not v.any():
            continue
        nv = int(v@G@v)
        if nv%4:
            continue
        a = G@v % 2
        if nv%8==4:
            v[np.nonzero(a)[0][0]] += 2
        vs.append(v)
        bits.append(int(a @ (1 << np.arange(32,dtype=np.int64))))
    return vs,bits


def neighbour(G,v):
    # nb.neighbour followed by nb.lll, retaining the basis change P/2.
    a = G@v % 2
    k = int(np.nonzero(a)[0][0])
    H = 2*eye
    H[k] += 2*a
    h = pari.mathnf(pari.matrix(32,33,np.column_stack((H,v)).ravel().tolist()))
    g = pari.matrix(32,32,G.ravel().tolist())
    q = h.mattranspose()*g*h/4
    u = pari.qflllgram(q)
    p = h*u
    d = 4*p**-1
    if pari.denominator(d)!=1 or pari.denominator(q)!=1:
        raise ArithmeticError('neighbour')
    new = np.array((u.mattranspose()*q*u).python(),dtype=np.int64)
    P = np.array(p.python(),dtype=np.int64)
    col = (P&1).max(axis=0)
    B = eye.copy()
    B[np.nonzero(col)[0][0]] += col
    return new,(np.array(d.python(),dtype=np.int64),B)


class Carry:
    def __init__(self,work):
        self.path = Path(work)/'shell.bin'
        self.pending = None

    def step(self,G,rng,next_rng,force_full=False):
        # pending is valid only for this Gram and this random stream.
        if self.pending is None:
            new,_ = nb.random_step(G,rng)
            trans = None
        else:
            parent,state,v = self.pending
            if not np.array_equal(parent,G) or state!=rng.getstate():
                raise ValueError('stale proposal')
            new,trans = neighbour(G,v)
        self.pending = None
        result,stats = self.test(new,trans,next_rng,force_full)
        return new,result,stats

    def test(self,new,trans,next_rng,force_full=False):
        self.pending = None
        state_next = next_rng.getstate() if next_rng is not None else None
        vs,bits = proposals(new,random.Random(0) if next_rng is None else next_rng)
        if force_full:
            trans = None
        payload = str(int(trans is not None))+'\n'+old.text(new)
        if trans is not None:
            payload += old.text(trans[0])+old.text(trans[1])
        payload += ' '.join(map(str,bits))+'\n'
        proc = subprocess.run([BIN/'carry',self.path],input=payload,text=True,capture_output=True)
        if proc.returncode==0:
            witness = old.verify(new,proc.stdout)
            if witness is not None and old.builds(new,*witness):
                pick,fresh,nodes,lll,enum,check = proc.stderr.split()
                pick = int(pick)
                if pick>=0 and next_rng is not None:
                    self.pending = new.copy(),state_next,vs[pick]
                return dict(t1=1,by='probe',extremal=True,**{'class':witness[0]}),dict(
                    pick=pick,fresh=int(fresh),nodes=int(nodes),lll=float(lll),
                    enum=float(enum),check=float(check))
        if proc.returncode not in (0,2):
            proc.check_returncode()
        return old.t1(new),None
