"""Descent driver for the k=13 and k=12 strata (replaces drive13.py).
For each glue-orbit representative of one complement class C (k=13: glueorb rows of 15 uint16 = 13 sel, c_s, |stab|;
k=12: orb12 rows of 14 = 12 sel, c_s, |stab|, for one maximal t):
  skip if its key is already recorded -> build L -> full scan -> check det 1, even, extremal ->
  for EVERY 12- and 13-frame of L: complement invariant; if the class is tabulated, canonical key -> record;
  otherwise queue the complement (self-closure) -> verdict for this stratum (own / dup / other / higher) and the
  self-check that the frame L was built from gives back the orbit key.
Every scanned L is written with its fingerprint and hist0; the final list is the set of distinct fingerprints.
Write order for every lattice: queue file, output row, record keys. A key on disk therefore implies that the row of its
lattice is on disk too; the reverse order lost lattices when a run was cut in between (the resumed run skipped them).
A row that raises is written with verdict 'error' (and the reason), the next rows go on, and a later run of the same
task tries it again; the returned count 'unresolved' must be 0 before the task may be called done (dworker.py).
env RECHECK=1: do not skip recorded orbits (scan every given row again; see recheck.py).
usage: python3 drive.py K CLASSDIR T OUT.jsonl reps.bin [...]   (T: the t of the k=12 reps files; 0 for k=13)
env: TABLES13, TABLES12 (globs of table dirs), RECORDS (record file), QUEUE (queue file)."""
import subprocess, os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):   # one BLAS thread per worker: many workers per VM
    os.environ.setdefault(_v, '1')

import glob, hashlib, json, os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
for _d in ('half32', 'frame32'):   # registered-frame kernels (lab PR #68/#69); their .so are built by build.sh
    sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', _d))
import frame32
import frames, build, records, gscan
GLUE = gscan.enabled()
M_OF = {12: 66, 13: 78}
_cls = {}


def cls(k, d):
    if (k, d) not in _cls:
        if k == 13:
            import canon13; c = canon13.Class13(d)
        else:
            import canon12; c = canon12.Class12(d)
        _cls[(k, d)] = c
    return _cls[(k, d)]


def registry():
    reg = {12: {}, 13: {}}
    for k, pat in ((13, os.environ.get('TABLES13', 'tables13/*')), (12, os.environ.get('TABLES12', 'tables12/*'))):
        for d in sorted(glob.glob(pat)):
            f = os.path.join(d, 'info.json')
            if os.path.exists(f):
                reg[k][json.load(open(f))['inv']] = d
    return reg


def dual_reduced(G):
    """the same lattice in a basis whose dual basis is LLL-reduced: for unimodular L the coordinates of the norm-4
    vectors are bounded by sqrt(4 (G^-1)_ii), which LLL on G alone can leave above 127 (one glue basis had 165)"""
    P = frames.pari; Gi = frames.tonp(P.matadjoint(frames.M(np.asarray(G).tolist())), 32, 32)
    V = frames.tonp(P.qflllgram(frames.M(Gi.tolist())), 32, 32)
    U = frames.tonp(P.mattranspose(frames.M(V.tolist()) ** -1), 32, 32)
    return U.T @ np.asarray(G, dtype=np.int64) @ U


def coord_bound(G):
    """upper bound for the coordinates of the norm-4 vectors in the basis of G"""
    return float(np.sqrt(4 * np.linalg.inv(np.asarray(G, dtype=float)).diagonal().max()))


COORD_MAX = 120      # the scanners write int8 coordinates; change the basis before they can overflow
MAX_ERRORS = 5       # consecutive failing rows: something is wrong with the process or the machine, not with the rows


def cut_tail(path):
    """drop a last line without newline (a run cut while writing), or the next row would be glued to it"""
    if os.path.exists(path) and os.path.getsize(path):
        with open(path, 'rb+') as f:
            b = f.read()
            if not b.endswith(b'\n'):
                f.truncate(b.rfind(b'\n') + 1)


def rkey(k, inv, rep):
    return records.key('%d:%s' % (k, inv), rep)


def orbit_key(k, t, row):
    return tuple(sorted(int(s) for s in row[:13])) if k == 13 else (int(t),) + tuple(sorted(int(s) for s in row[:12]))


def scan_row(k, cdir, t, row, C, cand, own, reg, seenq, st):
    """scan one lattice: (output row, queue entries, record keys). Writes nothing."""
    t0 = time.time(); why = None
    G, det = build.build(C.GC.tolist(), C.DC, [int(cand[s]) for s in row[:k]], row[k], k)
    t1 = time.time(); r = dict(row=row, det=det)
    if coord_bound(G) > COORD_MAX:
        why = 'bound'
    else:
        try:
            d, V = gscan.scan(k, cdir, t, row, G) if GLUE else frames.scan(G)
        except subprocess.CalledProcessError as e:
            why = str(e)
    if why:                                  # skewed glue basis, or a failed scan: the same lattice in a short basis
        G = dual_reduced(G); d, V = frames.scan(G); r['rebased'] = why
    ts = time.time() - t1
    r['extremal'] = d['extremal']; queue = []; keys = []
    if det != 1 or not d['extremal']:
        r['verdict'] = 'bad'; return r, queue, keys, ts
    r['fp'] = hashlib.sha256(json.dumps(d['hist0'], separators=(',', ':')).encode()).hexdigest()[:32]
    r['kmax'] = max(frames.kof(m) for _, m in d['top']); r['hist0'] = d['hist0']; S = frames.Scan(G, V)
    verdict = 'own'; selfhit = False; nk = {12: 0, 13: 0}
    for x, m in d['top']:
        kk = {66: 12, 78: 13}.get(m)
        if kk is None:
            continue
        nk[kk] += 1; st['frames'] += 1
        E = S.frame(x)
        if len(E) != kk:                 # not a frame of kk orthogonal norm-8 vectors (seen only in large-Aut L)
            st['odd'] += 1; r.setdefault('odd', []).append([kk, len(E)]); continue
        inv = S.inv(E); rep = None; K = None
        if inv in reg[kk]:
            last = S.prepared if hasattr(S, "prepared") else S.last
            rep = frame32.representative(cls(kk, reg[kk][inv]), G, E, last)
            if rep is None:
                raise RuntimeError('invariant collision k=%d %s' % (kk, inv))
            keys.append((kk, inv, rep))
        elif (kk, inv) not in seenq and all((kk, inv) != (q['k'], q['inv']) for q in queue):
            K = frames.complement(G, E); GCp = K.T @ G @ K
            dC = int(round(abs(np.linalg.det(GCp.astype(float)))))
            if dC != {12: 2 ** 14, 13: 2 ** 15}[kk]:   # sqrt2 D_k not saturated in L: not a glue of this shape
                seenq.add((kk, inv)); st['odd'] += 1; r.setdefault('odd', []).append([kk, dC]); continue
            queue.append(dict(k=kk, inv=inv, gram=GCp.tolist(), src=r['fp']))
        if kk == k:
            if inv < C.inv:
                verdict = 'other'
            elif inv == C.inv:
                selfhit |= (rep == own)
                if rep < own and verdict == 'own':
                    verdict = 'dup'
    if not selfhit:
        raise RuntimeError('own frame not recovered: %s' % (row,))
    r['a12'], r['a13'] = nk[12], nk[13]
    r['verdict'] = 'higher' if r['kmax'] > k else verdict
    r['t'] = round(time.time() - t0, 2); r['ts'] = round(ts, 2)   # ts: the full scan alone
    return r, queue, keys, ts


def run(k, cdir, t, out, reps):
    reg = registry(); C = cls(k, cdir); assert C.inv in reg[k], 'class not in registry'
    rec_ = records.PartRecords(os.environ.get('RECORDS', os.path.join(os.path.dirname(out) or '.', 'records')),
                               os.environ.get('WORKER', 'w%d' % os.getpid()))
    RELOAD = int(os.environ.get('RELOAD', '200'))   # re-read this class's partition (other workers) every RELOAD orbits
    qfile = os.environ.get('QUEUE', out + '.queue.jsonl')
    cut_tail(out); cut_tail(qfile)
    seenq = {(json.loads(l)['k'], json.loads(l)['inv']) for l in open(qfile)} if os.path.exists(qfile) else set()
    done = set()
    if os.path.exists(out):
        for l in open(out):
            try:
                j = json.loads(l)
                if j['verdict'] != 'error' and not ('err' in j and j['verdict'] == 'bad'):   # failed rows are tried again
                    done.add(tuple(j['row']))
            except Exception: pass
    fo = open(out, 'a'); fq = open(qfile, 'a')
    st = dict(n=0, skip=0, own=0, dup=0, other=0, higher=0, bad=0, frames=0, recorded=0, queued=0, odd=0, rebased=0, error=0, tscan=0.0)
    errs = 0; unresolved = set(); recheck = os.environ.get('RECHECK') == '1'
    W = 15 if k == 13 else 14
    cand = C.cand if k == 13 else C.cand[t]
    g0, f0 = gscan.stats['glue'], gscan.stats['fallback']
    cap = int(os.environ.get('MAX_ROWS', '0'))   # tests only: stop after this many new rows (0 = all)
    for rf in reps:
        for row in np.fromfile(rf, dtype=np.uint16).reshape(-1, W):
            if cap and st['n'] >= cap:
                break
            row = [int(x) for x in row]
            if tuple(row) in done:
                continue
            st['n'] += 1; own = orbit_key(k, t, row)
            if st['n'] % RELOAD == 0:
                rec_.reload(k, C.inv)
            if not recheck and rec_.has(k, C.inv, own):
                st['skip'] += 1; fo.write(json.dumps(dict(row=row, verdict='skip')) + '\n'); continue
            try:
                r, queue, keys, ts = scan_row(k, cdir, t, row, C, cand, own, reg, seenq, st)
            except (OSError, MemoryError):   # the process or the machine: let the VM script start a fresh process
                raise
            except Exception as e:
                errs += 1; st['error'] += 1; unresolved.add(tuple(row))
                fo.write(json.dumps(dict(row=row, verdict='error', err=('%s: %s' % (type(e).__name__, e))[:500])) + '\n'); fo.flush()
                if errs >= MAX_ERRORS:
                    raise RuntimeError('%d rows in a row failed, last: %s' % (errs, e)) from e
                continue
            errs = 0; st[r['verdict']] += 1; st['tscan'] += ts; st['rebased'] += 'rebased' in r
            for q in queue:
                seenq.add((q['k'], q['inv'])); st['queued'] += 1; fq.write(json.dumps(q) + '\n')
            fq.flush(); fo.write(json.dumps(r) + '\n'); fo.flush()      # before the keys, see the top of the file
            for key in keys:
                st['recorded'] += rec_.add(*key)
    st['unresolved'] = len(unresolved)
    if GLUE:   # rows scanned from the complement table (PR #102/#103) and rows that fell back to the Gram scan
        st['gscan'] = gscan.stats['glue'] - g0; st['gfall'] = gscan.stats['fallback'] - f0
    return st


if __name__ == '__main__':
    k = int(sys.argv[1]); print(json.dumps(run(k, sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5:])))
