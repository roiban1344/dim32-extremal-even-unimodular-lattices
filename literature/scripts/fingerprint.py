"""Fingerprint of an extremal even unimodular lattice of rank 32 (the `fingerprint` of data/README.md).

usage: python3 fingerprint.py FPTOP GRAM.json ...     (a 32 x 32 Gram matrix, or its 528-entry upper triangle)
Prints one JSON line per file: name, extremal, fingerprint, hist0.

FPTOP is fptop.c of the lab (research/rank32/descent-speedup/fptop.c), built with
  gcc -O3 -march=native -fopenmp -DTOPM=66 -o fptop66 fptop.c -lm      (needs AVX-512)
The Gram matrix is LLL-reduced with PARI first; hist0 is the list [k(k-1)/2, a_k] over k >= 2 with a_k > 0,
and the fingerprint is the first 32 hex digits of SHA-256 of hist0 written without spaces."""
import hashlib, json, os, subprocess, sys
import cypari2
pari = cypari2.Pari()


def full(g):
    if isinstance(g[0], list):
        return [[int(x) for x in r] for r in g]
    G = [[0] * 32 for _ in range(32)]; t = 0
    for i in range(32):
        for j in range(i, 32):
            G[i][j] = G[j][i] = int(g[t]); t += 1
    return G


def reduce(G):
    M = pari.matrix(32, 32, [x for r in G for x in r])
    T = pari.qflllgram(M)
    R = pari.mattranspose(T) * M * T
    assert pari.matdet(R) == 1
    return [[int(R[i, j]) for j in range(32)] for i in range(32)]


def fingerprint(G, fptop):
    R = reduce(G)
    p = subprocess.run([fptop, '1'], input='\n'.join(' '.join(map(str, r)) for r in R), capture_output=True, text=True, check=True)
    d = json.loads(p.stdout)
    if not d.get('extremal'):
        return {'extremal': False, 'fingerprint': None, 'hist0': None}
    h = d['hist0']
    return {'extremal': True, 'fingerprint': hashlib.sha256(json.dumps(h, separators=(',', ':')).encode()).hexdigest()[:32], 'hist0': h}


if __name__ == '__main__':
    for f in sys.argv[2:]:
        r = fingerprint(full(json.load(open(f))), sys.argv[1])
        print(json.dumps({'name': os.path.basename(f)[:-5], **r}, separators=(',', ':')), flush=True)
