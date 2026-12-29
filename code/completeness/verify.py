"""Final completeness check of the rank-32 enumeration: one list of lattices from every source (descent stages 1-2,
the clean-up walk, S), each lattice checked to be even unimodular extremal, duplicates removed by fingerprint, and
the distinct lattices weighed against King's mass. Reads only; no cloud. See README.md for the argument.

  index   CONFIG OUT_DIR               every row of every source -> OUT_DIR/index.npz (one entry per built row) and
                                       OUT_DIR/index.json (per-row checks: fp = sha256(hist0), det, extremal flags)
  reps    OUT_DIR                      group the index by fp: same fp => same hist0, kmax, a12, a13; one representative
                                       per fp (S first, then lattices with a Gram, then descent rows) -> reps.npz
  check   CONFIG OUT_DIR SHARD NSHARD  rebuild every representative of this shard and check it: integral symmetric,
                                       even diagonal, det 1 (exact), no vector of norm <= 2 (PARI qfminim) ->
                                       OUT_DIR/check/SHARD_NSHARD.json (resumable; --rescan also recomputes the fp with
                                       the reference full scan fptop, env FP32/driver as in descent-audit/resample.py)
  spot    CONFIG OUT_DIR               one representative per complement class (k, class) and per Gram file, rebuilt
                                       and rescanned with the reference fptop: its fp must be the row's. Catches a
                                       rebuild from other tables than production's (~550 classes x 8 s) -> check/spot.json
  final   CONFIG OUT_DIR               all shards and spot present and clean; count, S, mass -> verdict (prints JSON)

CONFIG (JSON):
  {"descent": [{"k": 13, "dirs": [output roots, searched for k13_*.jsonl], "tables": dir of class dirs}, ...],
   "gram":    [jsonl(.gz) files, one lattice a line: fp, hist0, top, gram (528 upper-triangular entries, row-major, or
               32x32)],
   "S":       {"fp": s-fp jsonl.gz (label, fp, hist0, top), "db": classified-lattices.jsonl (label, aut)},
   "mass":    "1310037331282023326658917/238863431761920000",  "N": 11044268,
   "driver":  descent-driver dir (build.py, canon13/12)}
env JOBS: processes for check (default 4)."""
import array, collections, glob, gzip, hashlib, json, os, sys, time
from fractions import Fraction
import numpy as np

SRC_S, SRC_GRAM, SRC_DESC = 0, 1, 2
BUILT = {'own', 'dup', 'other', 'higher'}


def opener(p):
    return gzip.open(p, 'rb') if p.endswith('.gz') else open(p, 'rb')


def fp_of(hist0):
    return hashlib.sha256(json.dumps(hist0, separators=(',', ':')).encode()).hexdigest()[:32]


def sig_of(hist0):
    return int(hashlib.sha1(json.dumps(hist0, separators=(',', ':')).encode()).hexdigest()[:16], 16)


def tid_parse(tid):
    """k13_0_t0_r117_840[_s3_31] or k13_n1_t0_recover (recover.py) -> (k, class, t)"""
    a = tid.split('_')
    if a[-1] == 'recover':
        if len(a) < 4 or not a[-2].startswith('t') or not a[-2][1:].isdigit():
            raise ValueError('task id: %s' % tid)
        return int(a[0][1:]), '_'.join(a[1:-2]), int(a[-2][1:])
    if len(a) >= 6 and a[-2].startswith('s') and a[-2][1:].isdigit() and a[-1].isdigit() and a[-4].startswith('r'):
        a = a[:-2]
    return int(a[0][1:]), '_'.join(a[1:-3]), int(a[-3][1:])


def top_counts(top):
    m = collections.Counter(mm for _, mm in top)
    km = 0
    for mm in m:   # a k-frame gives m = k(k-1)/2 pairs
        kk = int(round((1 + (1 + 8 * mm) ** 0.5) / 2))
        km = max(km, kk)
    return km, m[66], m[78]


class Index:
    COLS = dict(hi='Q', lo='Q', sig='Q', kmax='B', a12='I', a13='I', src='B', fi='I', line='I')

    def __init__(self):
        self.a = {c: array.array(t) for c, t in self.COLS.items()}
        self.rows = array.array('H')        # 15 uint16 per descent entry (row padded with 0xffff for k=12)
        self.files = []                     # [src, path, k, class, t]

    def add(self, fp, sig, kmax, a12, a13, src, fi, line, row=None):
        v = int(fp, 16)
        for c, x in (('hi', v >> 64), ('lo', v & ((1 << 64) - 1)), ('sig', sig), ('kmax', kmax), ('a12', a12),
                     ('a13', a13), ('src', src), ('fi', fi), ('line', line)):
            self.a[c].append(x)
        r = (list(row) + [0xffff] * 15)[:15] if row is not None else [0xffff] * 15
        self.rows.extend(r)

    def save(self, d):
        np.savez(os.path.join(d, 'index.npz'), rows=np.array(self.rows, np.uint16).reshape(-1, 15),
                 **{c: np.array(v, dtype=np.dtype(self.COLS[c])) for c, v in self.a.items()})
        json.dump(self.files, open(os.path.join(d, 'files.json'), 'w'))


def cmd_index(cfg, out):
    os.makedirs(out, exist_ok=True); t0 = time.time()
    ix = Index(); fail = collections.Counter(); info = collections.Counter(); ex = collections.defaultdict(list)

    def bad(name, x):
        fail[name] += 1
        if len(ex[name]) < 20:
            ex[name].append(x)

    S = cfg.get('S')
    if S:
        aut = {}
        for l in open(S['db']):
            y = json.loads(l); aut[y['label']] = int(y['aut'])
        fi = len(ix.files); ix.files.append([SRC_S, S['fp'], 0, '', 0])
        labels = []
        for i, l in enumerate(opener(S['fp'])):
            y = json.loads(l)
            if fp_of(y['hist0']) != y['fp']:
                bad('S.fp_mismatch', y['label'])
            if y['label'] not in aut:
                bad('S.no_aut', y['label']); continue
            labels.append(y['label'])
            ix.add(y['fp'], sig_of(y['hist0']), *top_counts(y['top']), SRC_S, fi, i)
        info['S.rows'] = len(labels)
        json.dump({lab: aut[lab] for lab in labels}, open(os.path.join(out, 'S-aut.json'), 'w'))
    for p in cfg.get('gram', []):
        fi = len(ix.files); ix.files.append([SRC_GRAM, p, 0, '', 0])
        for i, l in enumerate(opener(p)):
            y = json.loads(l)
            if fp_of(y['hist0']) != y['fp']:
                bad('gram.fp_mismatch', [p, i])
            ix.add(y['fp'], sig_of(y['hist0']), *top_counts(y['top']), SRC_GRAM, fi, i); info['gram.rows'] += 1
    for D in cfg.get('descent', []):
        K = D['k']
        fs = sorted(f for d in D['dirs'] for f in glob.glob(os.path.join(d, '**', 'k%d_*.jsonl' % K), recursive=True)
                    if not f.endswith('.queue.jsonl'))
        for f in fs:
            k, c, t = tid_parse(os.path.basename(f)[:-6])
            fi = len(ix.files); ix.files.append([SRC_DESC, f, k, c, t])
            for i, l in enumerate(open(f, 'rb')):
                if b'"fp"' not in l:
                    if b'"bad"' in l and b'"err"' not in l:
                        bad('descent.bad_verdict', [f, i])   # det != 1 or not extremal: must never happen
                    info['descent.verdict.' + ('skip' if b'"skip"' in l else 'other')] += 1
                    continue
                try:
                    x = json.loads(l)
                except Exception:
                    info['descent.torn_line'] += 1; continue
                if x['verdict'] not in BUILT:
                    bad('descent.verdict', [f, i, x['verdict']]); continue
                if x.get('det') != 1 or not x.get('extremal'):
                    bad('descent.not_extremal_flag', [f, i])
                if fp_of(x['hist0']) != x['fp']:
                    bad('descent.fp_mismatch', [f, i])
                ix.add(x['fp'], sig_of(x['hist0']), x['kmax'], x['a12'], x['a13'], SRC_DESC, fi, i, x['row'][:k + 1])
                info['descent.rows.k%d' % k] += 1
    ix.save(out)
    rep = dict(fail=dict(fail), info=dict(info), examples=dict(ex), entries=len(ix.a['hi']), files=len(ix.files),
               seconds=round(time.time() - t0, 1))
    json.dump(rep, open(os.path.join(out, 'index.json'), 'w'), indent=1)
    return rep


def cmd_reps(out):
    t0 = time.time(); z = load(out, 'index.npz')
    hi, lo, src = z['hi'], z['lo'], z['src']
    o = np.lexsort((src, lo, hi))           # by fp, then S < gram < descent
    h, l = hi[o], lo[o]
    first = np.ones(len(o), bool); first[1:] = (h[1:] != h[:-1]) | (l[1:] != l[:-1])
    gid = np.cumsum(first) - 1
    rep = o[first]                          # first of each group: the preferred source
    # same fp => same invariants (hist0 hash, kmax, a12, a13)
    bad = {}
    for c in ('sig', 'kmax', 'a12', 'a13'):
        v = z[c][o]
        diff = v != v[first][gid]
        bad[c] = int(diff.sum())
    size = np.bincount(gid)
    np.savez(os.path.join(out, 'reps.npz'), rep=rep, size=size)
    res = dict(entries=len(o), distinct=int(len(rep)), same_fp_other_invariants=bad,
               reps_by_src={n: int((src[rep] == s).sum()) for n, s in (('S', 0), ('gram', 1), ('descent', 2))},
               fps_with_S=int(np.isin(np.arange(len(rep)), gid[src[o] == SRC_S]).sum()),
               max_group=int(size.max()) if len(size) else 0, seconds=round(time.time() - t0, 1))
    json.dump(res, open(os.path.join(out, 'reps.json'), 'w'), indent=1)
    return res


# ---- check: one process per worker, representatives grouped by file (one class table per process at a time) ----
_W = {}


def _init(cfg):
    drv = cfg['driver']; sys.path.insert(0, drv)
    for _d in ('half32', 'frame32'):
        sys.path.insert(1, os.path.join(drv, '..', _d))
    os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
    os.environ['FP32'] = os.path.join(drv, 'no-fast-scan')   # --rescan: frames.scan uses the reference fptop66 only
    import cypari2
    _W['pari'] = cypari2.Pari(); _W['pari'].allocatemem(int(float(os.environ.get('PARI_STACK', '300000000'))), silent=True)   # '5e8' as userdata.sh sets it
    _W['pari']('default(nbthreads,1)')         # Debian's PARI is the pthread build: by default every worker starts NP threads per call (#389)
    _W['cfg'] = cfg; _W['cls'] = {}


def gram_of_entry(f, row):
    src, path, k, c, t = f
    import build
    key = (k, c)
    if key not in _W['cls']:
        _W['cls'].clear()                          # one class table at a time: the k=12 tables are large
        tdir = next(D['tables'] for D in _W['cfg']['descent'] if D['k'] == k)
        if k == 13:
            import canon13; _W['cls'][key] = canon13.Class13(os.path.join(tdir, c))
        else:
            import canon12; _W['cls'][key] = canon12.Class12(os.path.join(tdir, c))
    C = _W['cls'][key]; cand = C.cand if k == 13 else C.cand[t]
    G, det = build.build(C.GC.tolist(), C.DC, [int(cand[s]) for s in row[:k]], int(row[k]), k)
    return G


def check_gram(G):
    """(ok, reason): G integral symmetric, even, det 1, no nonzero vector of norm <= 2"""
    P = _W['pari']
    G = [[int(x) for x in r] for r in np.asarray(G).tolist()]
    if len(G) != 32 or any(len(r) != 32 for r in G):
        return False, 'shape'
    if any(G[i][j] != G[j][i] for i in range(32) for j in range(i)):
        return False, 'symmetric'
    if any(G[i][i] % 2 for i in range(32)):
        return False, 'odd diagonal'
    from pmat import pmat                     # not pari.matrix: cypari2 < 2.2.9 leaks its entries (lab #64)
    M = pmat(32, 32, [x for r in G for x in r], P)
    if P.matdet(M) != 1:
        return False, 'det %s' % P.matdet(M)
    U = P.qflllgram(M)
    if len(U) != 32:                          # qflllgram drops dependent columns: not positive definite
        return False, 'not positive definite'
    M = P.mattranspose(U) * M * U
    if P.qfminim(M, 2, 0)[0] != 0:            # count of vectors (up to sign) of norm <= 2
        return False, 'norm 2 vector'
    return True, ''


def _check(job):
    f, items, rescan = job                    # items: [(entry, row or Gram)]
    out = []
    for e, data in items:
        t0 = time.time()
        try:
            G = data if f[0] == SRC_GRAM else gram_of_entry(f, data)
            ok, why = check_gram(G)
            r = dict(e=int(e), ok=ok)
            if not ok:
                r['why'] = why
            if ok and rescan:
                import frames
                d, _ = frames.scan(np.asarray(G, dtype=np.int64))
                r['fp'] = fp_of(d['hist0'])
        except Exception as ex:
            r = dict(e=int(e), ok=False, why='%s: %s' % (type(ex).__name__, str(ex)[:200]))
        r['t'] = round(time.time() - t0, 4); out.append(r)
    return out


def gram_full(g):
    if len(g) == 32:
        return np.array(g, dtype=np.int64)
    G = np.zeros((32, 32), dtype=np.int64); iu = np.triu_indices(32)
    if len(g) != len(iu[0]):
        raise ValueError('gram of %d entries' % len(g))
    G[iu] = g; G.T[iu] = g
    return G


def load(out, name):
    with np.load(os.path.join(out, name)) as z:   # into memory: an npz member is re-read on every access
        return {k: z[k] for k in z.files}


def strata_pick(z, R, size, files, per):
    """J5 (12-28): a stratified sample of the non-S representatives for check --rescan: in every stratum (descent: k
    and complement class; Gram: the file and k_max) at most PER, those found only once (size 1) first, then by fp. A wrong fp
    from the fast scanners would come from one scanner path or one class table, so every stratum is looked at."""
    keep = z['src'][R] != SRC_S; Rn, sz = R[keep], size[keep]
    fi = z['fi'][Rn]
    lab = ['d %s %s' % (f[2], f[3]) if f[0] == SRC_DESC else 'g ' + f[1] for f in files]
    ids = {x: i for i, x in enumerate(sorted(set(lab)))}       # stable across processes (unlike hash())
    key = np.array([ids[x] for x in lab], dtype=np.int64)[fi] * 256    # a Gram file (P2: 1.1M) also by k_max
    key += np.where(z['src'][Rn] == SRC_GRAM, z['kmax'][Rn], 0)
    o = np.lexsort((z['lo'][Rn], z['hi'][Rn], sz > 1, key))      # by stratum, then size 1 first, then fp
    k = key[o]; start = np.r_[0, np.nonzero(k[1:] != k[:-1])[0] + 1]
    rank = np.arange(len(o)) - np.repeat(start, np.diff(np.r_[start, len(o)]))
    return np.sort(Rn[o[rank < per]]), len(start)


def cmd_check(cfg, out, shard, nshard, rescan=False, strata=0):
    from multiprocessing import Pool
    z = load(out, 'index.npz'); r = load(out, 'reps.npz'); R = r['rep']
    files = json.load(open(os.path.join(out, 'files.json')))
    if strata:                                # check --rescan --strata PER: shard i of the stratified sample
        sel = strata_pick(z, R, r['size'], files, strata)[0][shard::nshard]
        name = 'strata%d_%d_%d.json' % (strata, shard, nshard)
    else:
        sel = R[(R % nshard) == shard]
        sel = sel[z['src'][sel] != SRC_S]     # S: Grams and extremality are verified by the public repository
        name = '%d_%d.json' % (shard, nshard)
    path = os.path.join(out, 'check', name); os.makedirs(os.path.dirname(path), exist_ok=True)
    if os.path.exists(path):
        return json.load(open(path))
    byfile = collections.defaultdict(list)
    for e in sel.tolist():
        byfile[int(z['fi'][e])].append(e)
    want_fp = {e: '%016x%016x' % (int(z['hi'][e]), int(z['lo'][e])) for e in sel.tolist()} if rescan else {}

    bs = 2 if rescan else 64                  # --rescan: ~12 s a lattice on Zen4, so small jobs keep the last ones short
    def batches():
        """lists of jobs; a Gram file is read once, in order, and handed out 20k lattices at a time"""
        desc = []
        for fi, es in sorted(byfile.items(), key=lambda kv: (files[kv[0]][3], kv[0])):
            if files[fi][0] == SRC_DESC:
                for a in range(0, len(es), bs):
                    desc.append((files[fi], [(e, z['rows'][e].tolist()) for e in es[a:a + bs]], rescan))
        yield desc
        for fi, es in byfile.items():
            if files[fi][0] != SRC_GRAM:
                continue
            want = {int(z['line'][e]): e for e in es}; buf = []
            for i, l in enumerate(opener(files[fi][1])):
                if i in want:
                    buf.append((want[i], gram_full(json.loads(l)['gram'])))
                    if len(buf) >= 20000:
                        yield [(files[fi], buf[a:a + bs], rescan) for a in range(0, len(buf), bs)]; buf = []
            if buf:
                yield [(files[fi], buf[a:a + bs], rescan) for a in range(0, len(buf), bs)]
    t0 = time.time(); n = 0; fails = []; tt = 0.0; ex = collections.Counter()
    with Pool(int(os.environ.get('JOBS', '4')), initializer=_init, initargs=(cfg,)) as p:
        for jobs in batches():
            for res in p.imap_unordered(_check, jobs):
                for r in res:
                    n += 1; tt += r['t']
                    if rescan and r['ok'] and r.get('fp') != want_fp[r['e']]:
                        r['ok'] = False; r['why'] = 'fp %s != %s' % (r.get('fp'), want_fp[r['e']])
                    if not r['ok']:
                        ex[r['why'].split(':')[0]] += 1
                        fails.append(r)
    rep = dict(shard=shard, nshard=nshard, strata=strata, checked=n, expected=int(len(sel)), failed=len(fails), fails=fails[:1000],
               reasons=dict(ex), rescan=rescan, cpu_s_per_lattice=round(tt / max(n, 1), 4),
               wall_s=round(time.time() - t0, 1))
    json.dump(rep, open(path + '.tmp', 'w')); os.replace(path + '.tmp', path)
    return rep


def cmd_spot(cfg, out):
    from multiprocessing import Pool
    z = load(out, 'index.npz'); R = load(out, 'reps.npz')['rep']
    files = json.load(open(os.path.join(out, 'files.json')))
    pick = {}                                  # (k, class) or Gram file -> first representative
    for e in R[z['src'][R] != SRC_S].tolist():
        f = files[int(z['fi'][e])]
        pick.setdefault((f[2], f[3]) if f[0] == SRC_DESC else f[1], e)
    jobs = []
    for e in pick.values():
        f = files[int(z['fi'][e])]
        if f[0] == SRC_DESC:
            data = z['rows'][e].tolist()
        else:
            ln = int(z['line'][e])
            data = next(gram_full(json.loads(l)['gram']) for i, l in enumerate(opener(f[1])) if i == ln)
        jobs.append((f, [(e, data)], True))
    t0 = time.time(); fails = []; n = 0
    with Pool(int(os.environ.get('JOBS', '4')), initializer=_init, initargs=(cfg,)) as p:
        for res in p.imap_unordered(_check, jobs):
            for r in res:
                n += 1; want = '%016x%016x' % (int(z['hi'][r['e']]), int(z['lo'][r['e']]))
                if r['ok'] and r.get('fp') != want:
                    r['ok'] = False; r['why'] = 'fp %s != %s' % (r.get('fp'), want)
                if not r['ok']:
                    fails.append(r)
    rep = dict(groups=len(pick), checked=n, failed=len(fails), fails=fails, wall_s=round(time.time() - t0, 1))
    path = os.path.join(out, 'check', 'spot.json'); os.makedirs(os.path.dirname(path), exist_ok=True)
    json.dump(rep, open(path, 'w'))
    return rep


def cmd_final(cfg, out):
    z = load(out, 'index.npz'); R = load(out, 'reps.npz')['rep']
    files = json.load(open(os.path.join(out, 'files.json')))
    ixr = json.load(open(os.path.join(out, 'index.json'))); rr = json.load(open(os.path.join(out, 'reps.json')))
    aut = json.load(open(os.path.join(out, 'S-aut.json'))) if os.path.exists(os.path.join(out, 'S-aut.json')) else {}
    problems = []
    if ixr['fail']:
        problems.append(['index', ixr['fail']])
    if any(rr['same_fp_other_invariants'].values()):
        problems.append(['same fp, other invariants', rr['same_fp_other_invariants']])
    # shards: all present, of one NSHARD, all clean
    sh = [json.load(open(p)) for p in glob.glob(os.path.join(out, 'check', '*_*.json'))
          if not os.path.basename(p).startswith('strata')]
    sp = os.path.join(out, 'check', 'spot.json')
    if not os.path.exists(sp):
        problems.append(['spot missing', 'run: verify.py spot'])
    elif json.load(open(sp))['failed']:
        problems.append(['spot failed', json.load(open(sp))['fails'][:20]])
    ns = {s['nshard'] for s in sh}; checked = sum(s['checked'] for s in sh); failed = sum(s['failed'] for s in sh)
    want = int((z['src'][R] != SRC_S).sum())
    if len(ns) != 1 or len(sh) != next(iter(ns), 0) or checked != want:
        problems.append(['check incomplete', dict(shards=len(sh), nshard=sorted(ns), checked=checked, want=want)])
    if failed:
        problems.append(['check failed', failed])
    # mass: an S representative weighs 1/|Aut| (its label's group), every other lattice 1/2 (Aut = {+-1}, theorem B:
    # its fp is not that of any lattice of S, so it is not isometric to one, so its group is {+-1})
    srep = R[z['src'][R] == SRC_S]
    lab = {}
    if aut:
        sf = [f for f in files if f[0] == SRC_S][0]
        for i, l in enumerate(opener(sf[1])):
            lab[i] = json.loads(l)['label']
    mS = sum((Fraction(1, aut[lab[int(z['line'][e])]]) for e in srep), Fraction(0))
    n_triv = len(R) - len(srep)
    mass = mS + Fraction(n_triv, 2)
    m = Fraction(cfg['mass']); N = int(cfg['N'])
    S_total = len(aut)
    if mass > m:   # more weight than all classes: two isometric lattices got different fps (the gap of README)
        problems.append(['mass exceeds King', str(mass - m)])
    res = dict(distinct=len(R), N=N, distinct_eq_N=len(R) == N, S_distinct=int(len(srep)), S_total=S_total,
               trivial_aut=n_triv, trivial_expected=N - S_total, mass=str(mass), mass_king=str(m),
               mass_eq=mass == m, mass_deficit=float(m - mass), missing_estimate=float(2 * (m - mass)),
               checked=checked, problems=problems)
    res['complete'] = (not problems) and mass == m and len(R) == N and len(srep) == S_total
    return res


if __name__ == '__main__':
    a = sys.argv
    if a[1] == 'index':
        print(json.dumps(cmd_index(json.load(open(a[2])), a[3]), indent=1))
    elif a[1] == 'reps':
        print(json.dumps(cmd_reps(a[2]), indent=1))
    elif a[1] == 'check':
        print(json.dumps({k: v for k, v in cmd_check(json.load(open(a[2])), a[3], int(a[4]), int(a[5]),
                                                     '--rescan' in a, int(a[a.index('--strata') + 1]) if '--strata' in a else 0
                                                     ).items() if k != 'fails'}, indent=1))
    elif a[1] == 'spot':
        print(json.dumps(cmd_spot(json.load(open(a[2])), a[3]), indent=1))
    elif a[1] == 'final':
        print(json.dumps(cmd_final(json.load(open(a[2])), a[3]), indent=1))
    else:
        sys.exit(__doc__)
