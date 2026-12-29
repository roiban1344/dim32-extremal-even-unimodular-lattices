"""Harada 2011 (arXiv 1104.3925) Figure 1: the codes C32,i (i=7..15), generator [I_i A | O 2B].
Reads the matrices A from pdftotext -layout output (rows of A have length 32-i, unique per i; row order is
immaterial up to code equivalence), builds L = (1/2){x : x mod 4 in C}, writes Gram matrices.
usage: harada_fig1.py HAR11.txt OUTDIR
HAR11.txt is `pdftotext -layout` of the author version https://www.math.is.tohoku.ac.jp/~mharada/Paper/Z4-32-II.pdf"""
import re, sys, json, collections, cypari2
pari = cypari2.Pari()
lines = open(sys.argv[1]).read().split('\n')
i0 = next(k for k, l in enumerate(lines) if 'we give generator matrices of the form (8)' in l)
i1 = next(k for k, l in enumerate(lines) if 'have minimum weight 4. By Theorem 1 in [18]' in l)
seg = '\n'.join(lines[i0:i1])
rows = collections.defaultdict(list)
for x in re.findall(r'\b[0-3]{17,25}\b', seg): rows[32 - len(x)].append([int(c) for c in x])
def kernel2(M, n):
    """basis of {y in F2^n : M y = 0}"""
    P = pari.matrix(len(M), n, [x % 2 for r in M for x in r])
    K = pari.matker(P * pari.Mod(1, 2))
    return [[int(pari.lift(K[a, b])) for a in range(n)] for b in range(len(K))]
for k in range(7, 16):
    A = rows[k]; assert len(A) == k, (k, len(A))
    G1 = [[1 if j == r else 0 for j in range(k)] + A[r] for r in range(k)]
    Dual = kernel2(G1, 32)            # C^(1)perp = C^(2), torsion code
    gens = [g for g in G1] + [[2 * x for x in d] for d in Dual] + [[4 if j == r else 0 for j in range(32)] for r in range(32)]
    M = pari.matrix(len(gens), 32, [x for g in gens for x in g])
    H = pari.mathnf(pari.mattranspose(M))   # columns = basis
    B = [[int(H[a, b]) for a in range(32)] for b in range(32)]
    G4 = [[sum(B[r][t] * B[s][t] for t in range(32)) for s in range(32)] for r in range(32)]
    assert all(x % 4 == 0 for r in G4 for x in r)
    G = [[x // 4 for x in r] for r in G4]
    assert all(G[r][r] % 2 == 0 for r in range(32))
    d = pari.matdet(pari.matrix(32, 32, [x for r in G for x in r])); assert d == 1, d
    json.dump(G, open(f'{sys.argv[2]}/harada_C32_{k}.json', 'w')); print(k, 'ok')
