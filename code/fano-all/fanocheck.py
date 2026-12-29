import sys, json, subprocess
from pathlib import Path
R=str(Path(__file__).resolve().parents[1])+'/'
for d in ('fanosib','eleven','two32'): sys.path.insert(0,R+d)
import numpy as np
from scipy.sparse.csgraph import connected_components
from neighbors import P, M, short
from bridge import h_basis
from lagrange import table, symplectic

A = table()
def gram(lower):
    G=np.zeros((32,32),dtype=np.int64); k=0
    for i in range(32):
        for j in range(i+1):
            G[i,j]=G[j,i]=lower[k]; k+=1
    return G

def frame(G,c):
    V=np.array(short(G,4),dtype=np.int64)   # one per sign pair
    assert len(V)==73440
    cls=(V%2)@(1<<np.arange(32)).astype(np.int64)
    idx={int(x):i for i,x in enumerate(cls)}
    lines=set()
    for i,x in enumerate(cls):
        j=idx.get(int(x)^c)
        if j is None: continue
        if V[i]@G@V[j]!=0: continue
        for v in (V[i]+V[j],V[i]-V[j]):
            v=v if v[np.flatnonzero(v)[0]]>0 else -v
            lines.add(tuple(v))
    E=np.array(sorted(lines),dtype=np.int64)
    return E

def a37(h):
    V=np.array(short(h,4),dtype=np.int64)
    Y=symplectic(h)
    labels=V@h@Y.T%2@(1<<np.arange(10))
    totals=np.bincount(labels,minlength=1024)[A].sum(1)
    hist=np.bincount(totals)
    n=0
    for a in A[totals==42]:
        v=V[np.isin(labels,a)]
        k,comp=connected_components(v@h@v.T!=0,directed=False)
        if k==7 and (np.bincount(comp)==6).all(): n+=1
    return n, int(totals.min()), int(hist[42]) if len(hist)>42 else 0

for line in open(sys.argv[1]):
    r=json.loads(line); G=gram(r['gram_lower'])
    out=subprocess.run([str(Path(__file__).resolve().parent/'f11'),'4'],input=' '.join(map(str,G.flat)),capture_output=True,text=True).stdout
    o=json.loads(out); res=[]
    for c in o['c11'][:int(sys.argv[2])]:
        E=frame(G,c)
        assert E.shape==(11,32), E.shape
        h,_,_=h_basis(G.astype(object),E)
        res.append([int(c)]+list(a37(np.array(h,dtype=np.int64))))
    print(json.dumps(dict(label=r['label'],aut=r['aut_order'],kmax=r['k_max'],a11=r['a'][10] if len(r['a'])>10 else 0,res=res)),flush=True)
