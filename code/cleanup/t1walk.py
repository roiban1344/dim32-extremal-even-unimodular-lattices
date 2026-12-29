"""Cleanup walker (Q004): the P2 random walk (enum-trivial/nb.py, every step is one sample of the mass-weighted
distribution) with an early test for a frame the descent builds from (12 or 13 lines, saturated) instead of the full fingerprint.
A step whose lattice has a frame of >= 12 lines (proven by the finished count of one class) costs ~0.2 s and keeps
only a counter. A step with no such frame (T=0: the descent cannot build it) gets the full scan and is written in
full to OUTDIR/t0-<seed>.jsonl. Every BATCH steps a line goes to OUTDIR/w<seed>.jsonl:
  {"step": next step, "n": steps in the batch, "t1": proven T>=1, "t0": T=0, "sec": wall seconds, "gram": last lattice}
so the walker resumes from its last batch line (steps are replayable: step s uses Random('c:<tag>:<seed>-s<s>'), tag =
env CLEANUP_TAG, e.g. aws:<VM name>; walks with different tags or seeds never coincide, and none repeats a P2 walk,
whose worker.py uses 'w<seed>-s<s>'). Every line carries the tag and the seed, for collect.py's duplicate check.
Usage: python3 t1walk.py OUTDIR SEED [MAX_STEPS]   (env CLEANUP_BIN, FPTOP, START_JSONL, BATCH=500, CHUNK; sh build.sh first)
In production run it in a loop that restarts it while it exits 3, with CHUNK=1000 (a multiple of BATCH)."""
import hashlib, json, os, random, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'enum-trivial'))
os.environ.setdefault('PARI_STACK', '5e8')
import nb   # noqa: E402
import ctypes as ct   # noqa: E402
sys.path.insert(0, os.path.join(HERE, '..', 'descent-driver'))
import frames   # noqa: E402  (complement: the same integer kernel as drive.py)

TAG = os.environ.get('CLEANUP_TAG', 'local')   # cloud and VM name in production (cloud/aws/userdata.sh)
BIN = os.environ.get('CLEANUP_BIN', os.path.join(HERE, '..', '..', '..', 'local', 'cleanup'))   # build.sh
PROBE = os.environ.get('PROBE', os.path.join(BIN, 'probe'))
T1CHECK = os.environ.get('T1CHECK', os.path.join(BIN, 't1check'))
# t1check exits 2 when a uint8 counter overflows (frames of >= 23 lines, very large Aut only; 2 of the 79 S lattices
# without a 12/13-line frame): then the uint16 full scan fptop66 (descent-driver/build.sh) decides from its top
FALLBACK = os.environ.get('FPTOP', os.path.join(HERE, '..', 'descent-driver', 'fptop66'))
_arr = np.ctypeslib.ndpointer(dtype=np.int64, ndim=2, flags=('C_CONTIGUOUS', 'ALIGNED'))
_shell = None


def shell_fn():
    global _shell
    if _shell is None:
        _shell = ct.CDLL(os.environ.get('COSET_LIB', os.path.join(BIN, 'coset.so'))).shell
        _shell.argtypes = [ct.c_int, _arr, ct.c_uint32, _arr]; _shell.restype = ct.c_int
    return _shell


def class_lines(G, x):
    """all norm-8 lines (one sign each) of the class x of L/2L, from prescan/coset.c (floating bounds), checked over Z:
    E G E^T = 8 I and every row in the class x. None if the check fails."""
    g = np.ascontiguousarray(np.asarray(G, dtype=np.int64)); v = np.empty((32, 32), np.int64)
    n = shell_fn()(32, g, int(x), v)
    if n <= 0:
        return None
    E = v[:n]
    if not np.array_equal(E @ g @ E.T, 8 * np.eye(n, dtype=np.int64)) or np.any((E & 1) != ((int(x) >> np.arange(32)) & 1)):
        return None
    return E


# TABLE_INVS: JSON {"12": [inv, ...], "13": [...]} of the complement classes that have a table (table_invs.py). The
# descent builds L from a frame only if the frame's complement class is in its tables (drive.py: inv in reg[k]); a
# lattice whose saturated 12/13-line frames all have complements outside the tables is not built either (12-27: 26
# S lattices of this kind, complement classes never queued). With TABLE_INVS such a lattice is t0 ('notab' in odd).
_tab = None
last_inv = None


def tables():
    global _tab
    if _tab is None:
        f = os.environ.get('TABLE_INVS')
        if f:
            d = json.load(open(f)); _tab = {int(k): set(v) for k, v in d.items()}
        else:
            _tab = {}
            print('t1walk: TABLE_INVS not set, so the complement class of a frame is not checked', file=sys.stderr)
    return _tab


_sig = None


def comp_inv(GC):
    """frames.comp_inv(GC) with its signature from compinv.c (the same value: test in README section 7; numpy's matmuls
    took 0.04 s with OpenBLAS and 0.5 s with Debian's reference BLAS). Falls back to frames.comp_inv if compinv.so fails."""
    global _sig
    if _sig is None:
        try:
            _sig = ct.CDLL(os.environ.get('COMPINV_LIB', os.path.join(BIN, 'compinv.so'))).sig
            _sig.argtypes = [ct.c_int, ct.c_int, _arr, _arr, _arr]; _sig.restype = ct.c_int
        except OSError:
            _sig = False
    if not _sig:
        return frames.comp_inv(GC)
    g = np.ascontiguousarray(np.asarray(GC, dtype=np.int64)); dim = g.shape[0]
    V = None
    if dim in (19, 20):   # coset.c's shell: one of each +- pair of the norm-4 vectors (floating bounds, checked here over Z)
        buf = np.zeros((4096, dim), dtype=np.int64); c = shell_fn()(dim, g, 0, buf)
        if c > 0:
            V = np.ascontiguousarray(buf[:c])
            if not np.all(np.einsum('ij,jk,ik->i', V, g, V) == 4):
                V = None
    if V is None:
        s = str(frames.pari('Vec(apply(Vec,Vec(qfminim(%s,4,,2)[3])))' % str(frames.M(g.tolist()))))
        V = np.ascontiguousarray(np.array(json.loads(s), dtype=np.int64))
    n = len(V)
    out = np.zeros((2 * n, 3), dtype=np.int64)
    if _sig(n, g.shape[0], V, g, out) != 0:
        return frames.comp_inv(GC)
    return hashlib.sha1(repr(sorted(map(tuple, out.tolist()))).encode()).hexdigest()


def builds(G, x, m):
    """drive.py's test for a frame the descent builds from (M_OF, 'odd'): the class x has exactly k = 12 (m = 66) or
    13 (m = 78) lines, sqrt2 D_k is saturated in L (the complement has determinant 2^(k+2)), and (with TABLE_INVS)
    the complement's invariant comp_inv is that of a class with a table. Sets last_inv to the invariant it computed."""
    global last_inv
    last_inv = None
    k = {66: 12, 78: 13}.get(m)
    E = class_lines(G, x) if k else None
    if E is None or len(E) != k:
        return False
    K = frames.complement(G, E); GC = K.T @ np.asarray(G, dtype=np.int64) @ K
    if int(frames.pari.matdet(frames.M(GC.tolist()))) != 2 ** (k + 2):
        return False
    tab = tables()
    if not tab:
        return True
    last_inv = comp_inv(GC)
    return last_inv in tab[k]


def text(G):
    return ''.join(' '.join(map(str, r)) + '\n' for r in G)


def upper(G):
    return [int(G[i, j]) for i in range(32) for j in range(i, 32)]


def from_upper(u):
    G = np.zeros((32, 32), dtype=np.int64); k = 0
    for i in range(32):
        for j in range(i, 32):
            G[i, j] = G[j, i] = u[k]; k += 1
    return G


def verify(G, raw):
    """probe's output: the pairs m of the class, then 12 rows in the same class mod 2 with E G E^T = 8 I in exact
    integers (from #188 probe.py). Returns (class as a 32-bit number, m), or None."""
    try:
        z = [int(v) for v in raw.split()]
    except ValueError:
        return None
    if len(z) != 385 or z[0] not in (66, 78):
        return None
    m, e = z[0], np.array(z[1:], dtype=object).reshape(12, 32)
    if not np.all(e % 2 == e[0] % 2):
        return None
    if not np.array_equal(e @ np.asarray(G).astype(object) @ e.T, 8 * np.eye(12, dtype=int)):
        return None
    x = sum((int(v) & 1) << i for i, v in enumerate(e[0]))
    return (x, m) if x else None


def t1(G):
    """{'t1': 1, 'class': x, 'by': 'probe'|'full'} if L has a frame the descent builds from (a class of exactly 66 or 78
    pairs whose frame is saturated, drive.py); otherwise the full scan's output with 't1': 0 and, when there were
    66/78 classes that the descent skips, 'odd': [[class, pairs], ...] (unsaturated) or [[class, pairs, inv], ...]
    (saturated, but the complement class has no table: TABLE_INVS).
    First probe (#188, integer witness of the first 66/78 class, ~0.14 s) and the saturation test of that class. If it
    gives no witness or the frame is odd, the full scan (t1check with T1FULL=1, or fptop66 when it overflows) and the
    test on every 66/78 class of its top."""
    s = text(G)
    p = subprocess.run([PROBE], input=s, capture_output=True, text=True, env=dict(os.environ, ENUMRED='10'))
    if p.returncode == 0:
        v = verify(G, p.stdout)
        # m from the scanner's count, the lines from coset.c: builds() needs both to agree (k(m) lines, saturated)
        if v is not None and builds(G, *v):
            return {'extremal': True, 't1': 1, 'class': v[0], 'by': 'probe'}
    p = subprocess.run([T1CHECK, '1'], input=s, capture_output=True, text=True, env=dict(os.environ, T1FULL='1'))
    by = 'full'
    if p.returncode == 2:
        p = subprocess.run([FALLBACK, '1'], input=s, capture_output=True, text=True,
                           env=dict(os.environ, TOPMIN='66', OMP_NUM_THREADS='1')); by = 'fptop'
    p.check_returncode(); d = json.loads(p.stdout); d['by'] = by
    if not d['extremal']:
        raise RuntimeError('non-extremal lattice reached')
    d['t1'] = 0; odd = []
    for x, m in d['top']:
        if m in (66, 78):
            if builds(G, x, m):
                d['t1'] = 1; d['class'] = x; break
            odd.append([x, m] if last_inv is None else [x, m, last_inv])   # [x, m, inv]: saturated, no table
    if not d['t1'] and odd:
        d['odd'] = odd
    return d


def main(outdir, seed, max_steps=0):
    os.makedirs(outdir, exist_ok=True)
    wpath, tpath = os.path.join(outdir, f'w{seed}.jsonl'), os.path.join(outdir, f't0-{seed}.jsonl')
    batch = int(os.environ.get('BATCH', '500'))
    step, G = 0, None
    if os.path.exists(wpath):
        good = []
        for line in open(wpath):
            try:
                r = json.loads(line); good.append(line.rstrip('\n') + '\n')
            except ValueError:
                pass   # torn last line
        if good:
            open(wpath, 'w').writelines(good); r = json.loads(good[-1]); step = r['step']; G = from_upper(r['gram'])
    if G is None:
        G = nb.lll(nb.load_start())
        rng0 = random.Random(f'cburn:{TAG}:{seed}')
        for _ in range(20):
            G, _ = nb.random_step(G, rng0)
    # CHUNK=n: exit with status 3 at the first batch line after n new steps, so that a wrapper starts a fresh process.
    # The process grows ~20 KB a step (cypari2; measured on c7a 12-27: 0.25 GB -> 2.1 GB in 6,400 steps), as the P2
    # walkers did (cloud/startup.sh restarts them every 200 samples). Resuming from the batch line keeps the walk the same.
    chunk = int(os.environ.get('CHUNK', '0')); stop = step + chunk if chunk else None
    with open(wpath, 'a') as w, open(tpath, 'a') as tz:
        while not max_steps or step < max_steps:
            if stop is not None and step >= stop:
                sys.exit(3)
            t0, n, c1, c0, cp = time.time(), 0, 0, 0, 0
            while n < batch and (not max_steps or step < max_steps):
                G, tries = nb.random_step(G, random.Random(f'c:{TAG}:{seed}-s{step}'))
                d = t1(G)
                if d['t1']:
                    c1 += 1; cp += d['by'] == 'probe'
                else:
                    c0 += 1
                    tz.write(json.dumps({'tag': TAG, 'step': step, 'seed': seed, 'hist0': d['hist0'], 'top': d['top'], 'odd': d.get('odd', []),
                                         'gram': upper(G)}, separators=(',', ':')) + '\n'); tz.flush()
                step += 1; n += 1
            w.write(json.dumps({'tag': TAG, 'seed': seed, 'step': step, 'n': n, 't1': c1, 'probe': cp, 't0': c0, 'sec': round(time.time() - t0, 2),
                                **({'tab': 1} if tables() else {}), 'gram': upper(G)}, separators=(',', ':')) + '\n'); w.flush()


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 0)
