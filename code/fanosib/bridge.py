"""Extract A3^7 data and an integral isometry from one 11-frame. No fixed H input."""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.sparse.csgraph import connected_components
from direct import build
from lagrange import symplectic, table
from neighbors import M, P, matrix, reduced, short


def h_basis(G,E):
    assert E.shape==(11,32) and np.array_equal(E@G@E.T,8*np.eye(11))
    assert not ((E-E[0])%2).any()
    f = E[0]@G%2
    K = np.eye(32,dtype=int)
    j = np.flatnonzero(f)[0]
    K[j] = -f
    K[j,j] = 2
    B = matrix(P.mathnf(M(np.column_stack([2*K,E[0]]))))
    p = E@G@B
    assert not (p%4).any()
    I,V = P.mathnf(M(p//4),1)
    assert np.array_equal(matrix(I),np.eye(11))
    Z = B.astype(object)@matrix(V)[:,:21]
    g = Z.T@G@Z
    assert not (g%4).any()
    h,U = reduced(g//4)
    assert P.matdet(M(h))==2048
    return h,Z@U,B.astype(object)@matrix(V)[:,21:]


def root_basis(h):
    V = short(h,4)
    labels = V@h@symplectic(h).T % 2 @ (1<<np.arange(10))
    A = table()
    totals = np.bincount(labels,minlength=1024)[A].sum(1)
    for a in A[totals==42]:
        v = V[np.isin(labels,a)]
        n,comp = connected_components(v@h@v.T!=0,directed=False)
        if n!=7 or not (np.bincount(comp)==6).all():
            continue
        roots = []
        for i in range(n):
            f = v[comp==i]
            x = f[0]
            y = next(z for z in f if abs(x@h@z)==2)
            z = next(z for z in f if x@h@z==0 and abs(y@h@z)==2)
            roots.extend([x,-y*(x@h@y//2),z*(x@h@y//2)*(y@h@z//2)])
        R = np.array(roots).T
        a3 = np.array([[2,-1,0],[-1,2,-1],[0,-1,2]])
        assert np.array_equal(R.T@h@R,2*np.kron(np.eye(7),a3))
        return R
    raise ValueError('No scaled A3^7 intermediate lattice for this H')


def pack(x):
    return int((x%2)@(1<<np.arange(len(x))))


def extract(G,E):
    h,Z,Y = h_basis(G,E)
    R = root_basis(h)
    X = 8*M(R)**-1
    assert P.denominator(X)==1
    D = P.mathnf(X)
    change = X**-1*D
    assert abs(P.matdet(change))==1
    Z = Z@matrix(change)
    h = (Z.T@G@Z)//4
    d = matrix(2*M(h)**-1)
    b = Z[np.flatnonzero(E[0]%2)[0]]%2
    assert np.array_equal(Z%2,np.outer(E[0]%2,b))
    w = Y.T@G@Z
    assert not (w%4).any()
    w = (w//4)%2
    data = dict(columns={str(i):''.join(map(str,x)) for i,x in enumerate(matrix(D).T)
                         if x[i]!=8}, b=pack(b),words=[pack(v) for v in w])
    A,B,f,_,_,rebuilt = build(data,True)
    assert np.array_equal(h,rebuilt)
    lift = E.T+Z@d@w.T
    assert not (lift%2).any()
    lift //= 2
    neg = (lift[np.flatnonzero(E[0]%2)[0]]-f[:11])%2
    lift -= E.T*neg
    T = np.column_stack([lift,Z])@B
    assert not (T%4).any()
    T //= 4
    assert abs(P.matdet(M(T)))==1 and np.array_equal(T.T@G@T,A)
    return data,T


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('assertions disabled')
    path,index,folder = sys.argv[1:]
    arrays = np.load(path)
    data,T = extract(arrays['G'],arrays['E'][int(index)])
    dest = Path(folder)
    dest.mkdir(parents=True,exist_ok=True)
    (dest/'construction.json').write_text(json.dumps(data)+'\n')
    (dest/'isometry.json').write_text(json.dumps(T.tolist())+'\n')
