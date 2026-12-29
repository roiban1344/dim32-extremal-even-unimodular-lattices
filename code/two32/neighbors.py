"""Exact lattice helpers. Basis vectors are columns. Use non-optimized Python."""
import hashlib
from math import isqrt
from pathlib import Path
import sys
import numpy as np
from cypari2 import Pari

ROOT = Path(__file__).resolve().parents[1]
P = Pari()
P.allocatemem(800000000,silent=True)


def M(a):
    a=np.asarray(a,dtype=object)
    return P.matrix(*a.shape,list(a.flat))


def matrix(a):
    assert P.denominator(a)==1
    return np.array(a.python(),dtype=np.int64)


def span(vectors):
    out = [np.zeros_like(vectors[0])]
    for v in vectors:
        if not any(np.array_equal(x,v) for x in out):
            out += [x ^ v for x in out]
    return np.stack(out)


def reduced(g):
    u=matrix(P.qflllgram(M(g)))
    assert abs(P.matdet(M(u)))==1
    h=u.T.astype(object)@g@u
    assert abs(h).max()<10000
    return h.astype(int),u


def over(g,x):
    i=np.flatnonzero(x)[0]
    B=2*np.eye(len(g),dtype=int)
    B[:,i]=x
    G=B.T.astype(object)@g@B
    assert not (G%4).any()
    return reduced(G//4)[0]


def short(g,bound):
    """One member per nonzero sign pair. Fraction-free elimination, exact integer bounds."""
    g=np.array(g)
    assert np.array_equal(g,g.T)
    if not bound:
        return np.zeros((0,len(g)),dtype=int)
    h,u=reduced(g)
    a=h.tolist()
    n=len(a)
    det=[1]
    for j in range(n):
        d=a[j][j]
        assert d>0
        for k in range(j+1,n):
            for l in range(j+1,n):
                z=d*a[k][l]-a[k][j]*a[j][l]
                assert z%det[-1]==0
                a[k][l]=z//det[-1]
        det.append(d)
    x=[0]*n
    out=[]

    def visit(i,r,zero):
        if i<0:
            if not zero:
                out.append(x[:])
            return
        d=det[i+1]
        offset=sum(a[i][j]*x[j] for j in range(i+1,n))
        b=det[i]*r
        t=isqrt(b)
        low=0 if zero else -((t+offset)//d)
        for v in range(low,(t-offset)//d+1):
            x[i]=v
            rem=b-(d*v+offset)**2
            assert rem>=0 and rem%d==0
            visit(i-1,rem//d,zero and v==0)
    visit(n-1,bound*det[-1],True)
    V=np.array(out,dtype=object).reshape(-1,n)@u.T
    assert abs(V).max(initial=0)<10000 and abs(g).max()<10000
    V=V.astype(int)
    assert (((V@g)*V).sum(axis=1)<=bound).all()
    return V


def invariant(A):
    if str(ROOT/'budget10k') not in sys.path:
        sys.path.insert(0,str(ROOT/'budget10k'))
    from fast_frames import signature
    assert abs(A).max()<=4
    s=signature(A)[0]
    return hashlib.sha1(repr(sorted(list(map(tuple,s.tolist()))*2)).encode()).hexdigest()
