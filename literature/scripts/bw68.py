"""Find g in Aut BW32 with minimal polynomial Phi_68 (Z[zeta_68]-structure), by random elements.
Phi_68(x) = Phi_17(-x^2), so g works iff h = -g^2 has h^17 = 1 and 1 + h + ... + h^16 = 0."""
import json, sys, random, numpy as np
row = json.load(open(sys.argv[1]))
gens = [np.array(g, dtype=np.int64).reshape(32, 32) for g in row['generators']]
n = 32; lo = row['gram_lower']; G = np.zeros((n, n), dtype=np.int64); t = 0
for i in range(n):
    for j in range(i + 1):
        G[i, j] = G[j, i] = lo[t]; t += 1
for g in gens:
    ok1 = (g.T @ G @ g == G).all(); ok2 = (g @ G @ g.T == G).all()
    assert ok1 or ok2
I = np.eye(n, dtype=np.int64)
def order(x, cap=2000):
    y = x.copy()
    for k in range(1, cap):
        if (y == I).all(): return k
        y = y @ x
    return None
def is68(g):
    h = -(g @ g); s = I.copy(); p = I.copy()
    for _ in range(16): p = p @ h; s = s + p
    return (p @ h == I).all() and (s == 0).all()
random.seed(1)
st = [g.copy() for g in gens] * 2 + [I.copy()] * 3
acc = I.copy()
for it in range(200000):
    i, j = random.sample(range(len(st)), 2)
    st[i] = st[i] @ st[j] if random.random() < .5 else st[j] @ st[i]
    acc = acc @ st[i]
    if it < 50: continue
    o = order(acc)
    if o and o % 68 == 0:
        g = np.linalg.matrix_power(acc, o // 68)
        if is68(g):
            print('found after', it, 'order', o); print(json.dumps(g.tolist())); break
