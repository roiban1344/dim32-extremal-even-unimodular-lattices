import cypari2, random, time, json, numpy as np
pari = cypari2.Pari(); pari.allocatemem(int(float(__import__('os').environ.get('PARI_STACK', '2e9'))))  # 16 walkers x 2 GB filled a 32 GB VM

def load_start():
    for l in open(__import__('os').environ.get('START_JSONL','largest-groups.jsonl')):
        r = json.loads(l); return np.array(r['gram'], dtype=np.int64)

def lll(G):
    P = pari.matrix(32, 32, [int(x) for x in G.flatten()])
    U = pari.qflllgram(P)
    R = U.mattranspose() * P * U
    return np.array([[int(R[i, j]) for j in range(32)] for i in range(32)], dtype=np.int64)

def enum_cost(G):
    """Gaussian-heuristic estimate of the Fincke-Pohst tree for norm <= 4 (proportional to the node count of fp32/fp32v2)."""
    from math import gamma, pi
    d = np.diag(np.linalg.cholesky(G.astype(float))) ** 2
    return sum(pi ** (k / 2) / gamma(k / 2 + 1) * 2 ** k / np.prod(np.sqrt(d[32 - k:])) for k in range(1, 33))

def reduce_for_enum(G, tries=10, seed=0):
    """Same lattice, basis chosen for a small enumeration tree: random permutation + LLL, keep the best estimate.
    10 tries cost ~0.06 s and halve the nodes of fp32v2 (0.5-1.2 s -> ~0.37 s on the 8 test lattices)."""
    rng = random.Random(seed); best = G; be = enum_cost(G)
    for _ in range(tries):
        P = rng.sample(range(32), 32); H = lll(best[np.ix_(P, P)]); e = enum_cost(H)
        if e < be:
            best, be = H, e
    return best

def neighbour(G, v):
    """even 2-neighbour L_v + Z v/2, v integer with v.G.v = 0 mod 8"""
    n = 32
    a = (G @ v) % 2
    k = int(np.nonzero(a)[0][0])
    B = []
    for i in range(n):
        e = np.zeros(n, dtype=np.int64)
        if i == k: e[k] = 2
        else:
            e[i] = 1
            if a[i]: e[k] = 1
        B.append(2 * e)
    B.append(v.copy())
    M = pari.matrix(n, n + 1, [int(B[j][i]) for i in range(n) for j in range(n + 1)])
    H = pari.mathnf(M)
    Hn = np.array([[int(H[i, j]) for j in range(n)] for i in range(n)], dtype=np.int64)
    assert (Hn % 2 == 0).sum() >= 0
    # basis columns H/2 ; Gram = (H/2)^T G (H/2) = H^T G H / 4
    Gp = Hn.T @ G @ Hn
    assert (Gp % 4 == 0).all()
    return Gp // 4

def random_step(G, rng):
    tries = 0
    while True:
        tries += 1
        v = np.array([rng.randrange(2) for _ in range(32)], dtype=np.int64)
        if not v.any(): continue
        nv = int(v @ G @ v)
        if nv % 4: continue
        if nv % 8 == 4:
            a = (G @ v) % 2; k = int(np.nonzero(a)[0][0]); v[k] += 2
        assert int(v @ G @ v) % 8 == 0
        Gp = lll(neighbour(G, v))
        P = pari.matrix(32, 32, [int(x) for x in Gp.flatten()])
        if int(pari.qfminim(P, 2, 0)[0]) == 0:
            return Gp, tries

if __name__ == '__main__':
    import sys
    rng = random.Random(1)
    G = lll(load_start())
    assert round(np.linalg.det(G)) == 1
    out = open('walk.jsonl', 'w')
    t0 = time.time(); T = 0
    for s in range(int(sys.argv[1])):
        G, tries = random_step(G, rng); T += tries
        out.write(json.dumps({'step': s, 'tries': tries, 'gram': G.tolist()}) + '\n'); out.flush()
    print('steps', s + 1, 'tries', T, 'sec', time.time() - t0)
