"""The fingerprint of an extremal even unimodular lattice of dimension 32 from any of its Gram matrices.

    python3 verify/identify.py < GRAMS                  (Python with NumPy: uses frames.py)
    python3 verify/identify.py FRAMES [THREADS] < GRAMS (frames.c compiled, README.md)

The input has one or more Gram matrices, each as 1024 integers; brackets and commas are ignored, so the output of
Sage, Magma or PARI/GP can be used. Any basis will do: the program first replaces it by an LLL-reduced one, in exact
integer arithmetic (frames needs small entries). For each matrix it prints the fingerprint and the frame distribution
a_1, a_2, ... The fingerprint finds the lattice in the list and on the site. A matrix takes about 2 minutes with
frames.py and about 50 s on one core with frames.c."""
import hashlib
import json
import re
import subprocess
import sys


def reduce_basis(G):
    """U G U^T for a unimodular U such that the basis is LLL-reduced (factor 3/4), or None if G is not positive definite.
    The integral LLL algorithm (H. Cohen, A Course in Computational Algebraic Number Theory, Algorithm 2.6.7): d[i] is
    the leading minor of order i, lam[i][j] = d[j + 1] mu_ij; every division below is exact."""
    n = len(G)
    d, lam = [1] + [0] * n, [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            u = G[i][j]
            for k in range(j):
                u = (d[k + 1] * u - lam[i][k] * lam[j][k]) // d[k]
            if j < i:
                lam[i][j] = u
            elif u <= 0:
                return None
            else:
                d[i + 1] = u
    U = [[int(i == j) for j in range(n)] for i in range(n)]

    def shorten(k, m):                         # b_k -= q b_m, so that |mu_km| <= 1/2
        q = (2 * lam[k][m] + d[m + 1]) // (2 * d[m + 1])
        if q:
            U[k] = [a - q * b for a, b in zip(U[k], U[m])]
            lam[k][m] -= q * d[m + 1]
            for i in range(m):
                lam[k][i] -= q * lam[m][i]

    k = 1
    while k < n:
        shorten(k, k - 1)
        c = lam[k][k - 1]
        if 4 * (d[k + 1] * d[k - 1] + c * c) < 3 * d[k] * d[k]:
            U[k], U[k - 1] = U[k - 1], U[k]
            for j in range(k - 1):
                lam[k][j], lam[k - 1][j] = lam[k - 1][j], lam[k][j]
            new = (d[k - 1] * d[k + 1] + c * c) // d[k]
            for i in range(k + 1, n):
                t = lam[i][k]
                lam[i][k] = (d[k + 1] * lam[i][k - 1] - c * t) // d[k]
                lam[i][k - 1] = (new * t + c * lam[i][k]) // d[k + 1]
            d[k] = new
            k = max(1, k - 1)
        else:
            for m in range(k - 2, -1, -1):
                shorten(k, m)
            k += 1
    UG = [[sum(a * G[k][j] for k, a in enumerate(r) if a) for j in range(n)] for r in U]
    return [[sum(a * b for a, b in zip(r, s)) for s in U] for r in UG]


def main():
    if len(sys.argv) > 3:
        sys.exit(__doc__)
    if len(sys.argv) == 1:
        try:
            import frames                       # frames.py, next to this file
        except ImportError as e:
            sys.exit(f"{e}: install NumPy (pip install numpy), or give a compiled frames.c")
    numbers = re.findall(r"-?\d+", sys.stdin.read())
    if not numbers or len(numbers) % 1024:
        sys.exit(f"{len(numbers)} integers: a Gram matrix has 1024")
    bad = False
    for start in range(0, len(numbers), 1024):
        m = [int(x) for x in numbers[start:start + 1024]]
        G = [m[32 * i:32 * i + 32] for i in range(32)]
        if any(G[i][j] != G[j][i] for i in range(32) for j in range(i)):
            r = {"error": "not symmetric"}
        elif (R := reduce_basis(G)) is None:
            r = {"error": "not positive definite"}
        elif len(sys.argv) == 1:
            r = frames.frame_distribution(R)
        else:
            text = "\n".join(" ".join(map(str, row)) for row in R) + "\n"
            out = subprocess.run(sys.argv[1:], input=text, stdout=subprocess.PIPE, text=True).stdout
            r = json.loads(out) if out else {"error": "frames gave no answer"}
        if "error" in r:
            print("error:", r["error"])
            bad = True
            continue
        pairs = [[k * (k - 1) // 2, n] for k, n in enumerate(r["a"], 1) if k >= 2 and n]
        text = json.dumps(pairs, separators=(",", ":"))
        print(hashlib.sha256(text.encode()).hexdigest()[:32], r["a"], flush=True)
    sys.exit(bad)


if __name__ == "__main__":
    main()
