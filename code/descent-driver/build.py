"""Build the lattice L from a frame R = sqrt2 D_k, its complement C and a glue map phi: A_R -> A_C.
Glue is given by the A_C classes (as Disc indices) of rho_1..rho_k (classes of eps_i/sqrt2) and rho_s
(class of (eps_1+...+eps_k)/(2 sqrt2)). L = R + C + sum Z (x_g, y_g) over g in {rho_i, rho_s}."""
import numpy as np, cypari2
pari = cypari2.Pari()
from pmat import pmat


def Dk_basis(k):
    """columns v_j (eps coords) of the D_k basis used in glue.py: v_j = e_j - e_{j+1} (j<k-1), v_{k-1} = e_{k-2}+e_{k-1}."""
    B = np.zeros((k, k), dtype=np.int64)
    for j in range(k - 1):
        B[j, j] = 1; B[j + 1, j] = -1
    B[:, k - 1] = 0; B[k - 2, k - 1] = 1; B[k - 1, k - 1] = 1
    return B


def M(A):
    A = [[int(x) for x in r] for r in A]
    return pmat(len(A), len(A[0]), [x for r in A for x in r], pari)


def build(GC, DC, img_rho, img_s, k):
    """returns the 32x32 Gram of L (LLL-reduced) and its determinant"""
    n = 32 - k
    B = Dk_basis(k); GR = 2 * B.T @ B
    GRi = M(GR) ** -1; GCi = M(GC) ** -1
    rows = []
    for j in range(k):                       # R
        rows.append([1 if t == j else 0 for t in range(k)] + [0] * n)
    for j in range(n):                       # C
        rows.append([0] * k + [1 if t == j else 0 for t in range(n)])
    def cpart(idx):
        a = DC.unindex(int(idx)); w = DC.W.dot(np.array(a, dtype=object))
        return list(GCi * pari.Col([int(t) for t in w]))
    for i in range(k):                       # rho_i: dual coords w_j = eps_i . v_j = B[i, j]
        x = list(GRi * pari.Col([int(t) for t in B[i, :]]))
        rows.append(x + cpart(img_rho[i]))
    sw = (np.full(k, 0.5) @ B)               # rho_s: dual coords (1/2) sum_i B[i, j]
    x = list(GRi * pari.Col([pari(int(round(2 * t))) / 2 for t in sw]))
    rows.append(x + cpart(img_s))
    X = pmat(len(rows), 32, [pari(v) for r in rows for v in r], pari)
    den = pari.denominator(X)
    H = pari.mathnf(pari.mattranspose(X * den))          # columns: integral basis of den*L
    Bl = pari.mattranspose(H) / den                      # rows: basis of L in R+C coords
    Qn = np.zeros((32, 32), dtype=np.int64); Qn[:k, :k] = GR; Qn[k:, k:] = np.array(GC, dtype=np.int64)
    Q = M(Qn)
    G = Bl * Q * pari.mattranspose(Bl)
    d = pari.matdet(G)
    U = pari.qflllgram(G); G = pari.mattranspose(U) * G * U
    return np.array([[int(G[i, j]) for j in range(32)] for i in range(32)], dtype=np.int64), int(d)
