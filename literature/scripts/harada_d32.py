"""Gram matrices of the Construction A4 lattices (1/2){x : x mod 4 in D32,i} of [Har11, §3.3], i = 1..80.
usage: python3 harada_d32.py z4-32.txt OUTDIR
z4-32.txt is the author's file https://www.math.is.tohoku.ac.jp/~mharada/Paper/z4-32.txt (not redistributed here):
80 blocks of 16 rows, the matrices M_i of the generator matrices [I16 | M_i]."""
import json, sys


def matrices(path):
    blocks, cur = [], []
    for line in open(path):
        line = line.strip().rstrip(',')
        if not line:
            if cur: blocks.append(cur); cur = []
            continue
        cur.append([int(x) for x in line.split(',')])
    if cur: blocks.append(cur)
    return blocks


def gram(M):
    # basis rows: (e_i, M_i) for i < 16 and (0, 4 e_j); the lattice is spanned by them / 2
    B = [[1 if j == i else 0 for j in range(16)] + list(M[i]) for i in range(16)] + [[0] * 16 + [4 if j == i else 0 for j in range(16)] for i in range(16)]
    G4 = [[sum(a * b for a, b in zip(r, s)) for s in B] for r in B]
    assert all(x % 4 == 0 for r in G4 for x in r)
    G = [[x // 4 for x in r] for r in G4]
    assert all(G[i][i] % 2 == 0 for i in range(32))
    return G


if __name__ == '__main__':
    Ms = matrices(sys.argv[1]); assert len(Ms) == 80 and all(len(m) == 16 for m in Ms)
    for i, M in enumerate(Ms, 1):
        json.dump(gram(M), open(f'{sys.argv[2]}/harada_D32_{i}.json', 'w'))
