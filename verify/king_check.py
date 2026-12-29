"""Checks King's table of masses of 32-dimensional even unimodular lattices by root system [Kin03].

King's table is part of the arXiv source of [Kin03] and is not redistributed here:

  curl -L -o kin03.tar.gz https://arxiv.org/e-print/math/0012231 && tar -xzf kin03.tar.gz table.txt
  python3 verify/king_check.py table.txt

The script needs only the Python standard library. It checks, in exact rational arithmetic,
1. the SHA-256 of table.txt;
2. that the masses of all 13,218 rows (the column "mass * order of Weyl group" divided by |W(R)|) add up to the
   Smith-Minkowski-Siegel mass of II_32, |B_16|/32 * prod_{j=1}^{15} |B_{2j}|/(4j);
3. that the root-weighted sum, sum_R #roots(R) * mass(R), equals mass(II_32) * (-32/B_16): by Siegel-Weil the
   genus average of the theta series is E_16, whose coefficient of q is -32/B_16 = 16320/3617;
4. that the row of the empty root system is the mass m used by kit.py.
Check 2 says that m equals mass(II_32) minus the masses of the lattices with roots; check 3 does not involve m and
tests those other rows. Neither recomputes King's local masses of the individual root systems.
Exit status 0 exactly when every check passes.
"""
import re, sys, hashlib
from fractions import Fraction as F
from math import factorial

SHA256 = '93000cc6c28f46ffbf6856cb009faddcc5799444a4a0d856d65ce21bee90177f'
M = F('1310037331282023326658917/238863431761920000')   # the value used by kit.py

def bernoulli(n):
    B = [F(0)] * (n + 1); B[0] = F(1)
    for m in range(1, n + 1):
        B[m] = -sum(F(factorial(m + 1), factorial(k) * factorial(m + 1 - k)) * B[k] for k in range(m)) / (m + 1)
    return B

def weyl(comp):
    t, n = comp[0], int(comp[1:])
    if t == 'a': return factorial(n + 1)
    if t == 'd': return 2 ** (n - 1) * factorial(n)
    return {6: 51840, 7: 2903040, 8: 696729600}[n]

def roots(comp):
    t, n = comp[0], int(comp[1:])
    return n * (n + 1) if t == 'a' else 2 * n * (n - 1) if t == 'd' else {6: 72, 7: 126, 8: 240}[n]

data = open(sys.argv[1], 'rb').read()
ok = []
def check(name, cond, *info):
    ok.append(bool(cond)); print('PASS' if cond else 'FAIL', name, *info)
check('sha256 of table.txt', hashlib.sha256(data).hexdigest() == SHA256, hashlib.sha256(data).hexdigest())
rows = []
for line in data.decode().replace('\r', '').splitlines():
    m = re.match(r'\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+(?:/\d+)?)\s+[\d.]+\s*(.*)$', line)
    if not m: continue
    rank, det, nr, val, rs = m.groups()
    W, R, rk = 1, 0, 0
    for tok in rs.split():
        c, _, e = tok.partition('^'); e = int(e or 1)
        W *= weyl(c) ** e; R += roots(c) * e; rk += int(c[1:]) * e
    assert R == int(nr) and rk == int(rank), line
    rows.append((rs.strip(), F(val) / W, R))
check('number of rows', len(rows) == 13218, len(rows))
B = bernoulli(32)
k = 16
mII = abs(B[k]) / (2 * k)
for j in range(1, k):
    mII *= abs(B[2 * j]) / (4 * j)
tot = sum(m for _, m, _ in rows)
check('sum of the masses = mass(II_32)', tot == mII, mII)
avg_roots = -2 * k / B[k]          # E_16 = 1 - (2k/B_k) sum sigma_{k-1}(n) q^n ; coefficient of q
tr = sum(m * R for _, m, R in rows)
check('sum of #roots * mass = mass(II_32) * (-32/B_16)', tr == mII * avg_roots, avg_roots)
m0 = next(m for rs, m, _ in rows if rs == '')
check('the row of the empty root system is m', m0 == M, m0)
sys.exit(0 if all(ok) else 1)
