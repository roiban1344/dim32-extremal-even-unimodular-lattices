import numpy as np, cypari2, json, subprocess, os
from fractions import Fraction
# PARI_STACK (bytes): the pages a worker touches stay resident, so the descent workers use a small stack
# (dworker sets 3e8 by default); table builders keep 2e9
pari=cypari2.Pari(); pari.allocatemem(int(float(os.environ.get('PARI_STACK', 2e9))), silent=True)
from pmat import pmat
def M(g): g=[[int(x) for x in r] for r in g]; return pmat(len(g),len(g),[x for r in g for x in r])
def tonp(P,r,c): return np.array([[int(P[i,j]) for j in range(c)] for i in range(r)],dtype=object)
class Disc:
    """discriminant form of even lattice with Gram G: A = Z^n/G Z^n in dual coords."""
    def __init__(self,G):
        G=[[int(x) for x in r] for r in G]; n=len(G); self.n=n; self.G=np.array(G,dtype=object)
        U,V,D=pari.matsnf(M(G),1)
        U=tonp(U,n,n); D=[int(D[i,i]) for i in range(n)]
        self.U=U; idx=[i for i in range(n) if D[i]>1]; self.idx=idx; self.d=[D[i] for i in idx]
        Ui=tonp(pari.matinverseimage(M(U.tolist()),pari.matid(n)) if False else pari.mattranspose(pari.mattranspose(M(U.tolist()))**-1),n,n)
        self.W=Ui[:,idx]                 # dual-coord reps of SNF generators
        Gi=pmat(n,n,[x for r in G for x in r])**-1
        self.Gi=np.array([[Fraction(str(Gi[i,j])) for j in range(n)] for i in range(n)],dtype=object)
        Q=self.W.T.dot(self.Gi).dot(self.W)
        den=1
        for x in Q.flatten(): den=np.lcm(den,Fraction(x).denominator)
        self.den=int(den); self.Q=np.array([[int(Fraction(x)*den) for x in r] for r in Q],dtype=np.int64)
        self.N=int(np.prod(self.d))
    def coords(self,w):  # dual coords w (int vector) -> SNF coords
        a=self.U.dot(np.array(w,dtype=object))
        return tuple(int(a[i])%self.d[k] for k,i in enumerate(self.idx))
    def index(self,a):
        r=0
        for x,dk in zip(a,self.d): r=r*dk+x
        return r
    def unindex(self,r):
        a=[]
        for dk in reversed(self.d): a.append(r%dk); r//=dk
        return tuple(reversed(a))
    def qden(self,a):  # q(a)*den mod 2*den
        a=np.array(a,dtype=np.int64); return int(a@self.Q@a)%(2*self.den)
    def bden(self,a,b): a=np.array(a,dtype=np.int64); b=np.array(b,dtype=np.int64); return int(a@self.Q@b)%self.den
    def minreps(self,bound=4):
        code='''(G,U,idx,d,B,N,den)->my(Gi=G^-1*den,m=vector(N,i,-1),R=vector(N));
          m[1]=0; R[1]=vectorv(#G);
          forqfvec(w,Gi,B*den-1,my(a=U*w,r=0,r2=0,nm=qfeval(Gi,w));for(k=1,#idx,r=r*d[k]+(a[idx[k]]%d[k]);r2=r2*d[k]+((-a[idx[k]])%d[k]));
             if(m[r+1]<0||nm<m[r+1],m[r+1]=nm;R[r+1]=w);if(m[r2+1]<0||nm<m[r2+1],m[r2+1]=nm;R[r2+1]=-w));[m,R]'''
        res=pari(code)(M(self.G.tolist()),M(self.U.tolist()),[i+1 for i in self.idx],self.d,bound,self.N,self.den)
        m=[int(x) for x in res[0]]; reps=[]
        for i in range(self.N):
            reps.append(None if m[i]<0 else [int(t) for t in res[1][i]])
        return np.array(m,dtype=np.int64),reps
    def minnorms(self,bound=4):
        """min norm*den of each class (only < bound), -1 if >= bound. uses GP loop."""
        n=self.n
        Gs=M(self.G.tolist())
        code='''(G,U,idx,d,B,N,den)->my(Gi=G^-1*den,m=vector(N,i,-1));
          m[1]=0;
          forqfvec(w,Gi,B*den-1,my(a=U*w,r=0,r2=0,nm=qfeval(Gi,w));for(k=1,#idx,r=r*d[k]+(a[idx[k]]%d[k]);r2=r2*d[k]+((-a[idx[k]])%d[k]));
             if(m[r+1]<0||nm<m[r+1],m[r+1]=nm);if(m[r2+1]<0||nm<m[r2+1],m[r2+1]=nm));m'''
        f=pari(code)
        res=f(Gs,M(self.U.tolist()),[i+1 for i in self.idx],self.d,bound,self.N,self.den)
        return np.array([int(x) for x in res],dtype=np.int64)
