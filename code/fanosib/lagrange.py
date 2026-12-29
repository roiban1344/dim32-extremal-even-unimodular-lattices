"""Lagrangians in a binary symplectic space of dimension ten."""
from itertools import combinations
import numpy as np


def words(n):
    return (np.arange(1 << n)[:, None] >> np.arange(n)) & 1


def lagrangians():
    alphabet = words(5)
    pack = 1 << np.arange(5)
    for r in range(6):
        rows = words(r)
        i,j = np.triu_indices(r)
        forms = np.zeros((1 << len(i),r,r), dtype=int)
        forms[:,i,j] = forms[:,j,i] = words(len(i))
        for piv in combinations(range(5), r):
            free = [(i,j) for i,p in enumerate(piv) for j in range(p+1,5) if j not in piv]
            X = np.eye(5, dtype=int)[list(piv)]
            for v in words(len(free)):
                for (i,j),x in zip(free,v):
                    X[i,j] = x
                Y = (alphabet[~(alphabet@X.T % 2).any(1)]@pack) << 5
                base = rows@X % 2 @ pack
                z = base + ((rows@forms % 2 @ pack[list(piv)]) << 5)
                yield (z[:,:,None] ^ Y).reshape(-1,32)


def table():
    a = np.vstack(list(lagrangians()))
    assert a.shape == (75735,32)
    assert len(np.unique(np.sort(a,axis=1), axis=0)) == len(a)
    return a


def symplectic(h):
    W = np.eye(len(h), dtype=int)
    p,q = [],[]
    while (W@h@W.T % 2).any():
        i,j = np.argwhere(W@h@W.T % 2)[0]
        a,c = W[i],W[j]
        p.append(a)
        q.append(c)
        W = np.delete(W,[i,j],axis=0)
        W = (W + np.outer(W@h@a,c) + np.outer(W@h@c,a)) % 2
    assert len(p)==5
    return np.vstack((p,q))
