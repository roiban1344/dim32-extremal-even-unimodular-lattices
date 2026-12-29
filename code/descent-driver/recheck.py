"""Find lattices that a cut run lost: orbits marked 'skip' whose lattice is in no output (12-26 incident: records had
been uploaded before the output rows). The lattice of a skipped orbit is rebuilt and scanned, and its fingerprint is
looked up in all outputs; an orbit whose lattice is absent goes into a reps file for drive.py with RECHECK=1.
  select  python3 recheck.py select CAND.tsv [--all | --sample N] OUTPUT_DIR [...]
          writes the skipped rows to check (lines: k class t row) and CAND.tsv.fps (all fingerprints, 32 hex each).
          Default: runs of 3 or more skips that the skip rate of their file does not explain (p < 0.1 over the file);
          --all: every skipped row; --sample N: N random skipped rows outside those runs (to bound what runs miss)
  tasks   python3 recheck.py tasks CAND.tsv WORK TABLES13_DIR TABLES12_DIR PROCESSES OUTPUT_DIR [...]
          finished tasks (done/ markers) whose output lacks rows, found by enumerating their orbits again; the absent
          rows are appended to CAND.tsv (run it after select, before scan)
  scan    python3 recheck.py scan CAND.tsv MISSING.tsv TABLES13_DIR TABLES12_DIR [PROCESSES]   (resumable)
  reps    python3 recheck.py reps MISSING.tsv DIR    writes DIR/<k>_<class>_t<t>.bin, then for each file:
          RECHECK=1 python3 drive.py K CLASSDIR T OUT.jsonl FILE.bin
OUTPUT_DIR is searched recursively for k*_t*_r*_*.jsonl (task ids of plan.py, with or without the
sub-chunk suffix _s<s>_<S>). Give the outputs of every cloud, or
lattices that the other cloud holds look lost."""
import collections, glob, hashlib, json, math, os, random, re, subprocess, sys

TID = re.compile(r'(?:^|[/_])k(12|13)_([^/]+)_t(\d+)_r\d+_\d+(?:_s\d+_\d+)?\.jsonl$')


def runs(verdicts, least=3, p=0.1):
    """(start, length) of the runs of 'skip' that the rest of the file does not explain"""
    n = len(verdicts); s = verdicts.count('skip'); i = 0; out = []
    while i < n:
        j = i
        while j < n and verdicts[j] == 'skip':
            j += 1
        L = j - i
        if L >= least:
            q = min(1, (s - L + .5) / (n - L + 1))
            if L * math.log10(q) + math.log10(n) < math.log10(p):
                out.append((i, L))
        i = max(j, i) + 1
    return out


def select(cand, dirs, mode, num):
    fps = set(); rows = []; rest = []
    for d in dirs:
        for f in glob.glob(os.path.join(d, '**', '*.jsonl'), recursive=True):
            m = TID.search(f)
            if not m:
                continue
            R = []
            for l in open(f, errors='replace'):
                try:
                    j = json.loads(l)
                except ValueError:
                    continue
                if j.get('verdict') != 'error':
                    R.append((j['row'], j['verdict'])); fps.update([j['fp']] if 'fp' in j else [])
            inrun = {x for i, L in runs([v for _, v in R]) for x in range(i, i + L)}
            for x, (row, v) in enumerate(R):
                if v == 'skip':
                    (rows if mode == 'all' or x in inrun else rest).append((*m.groups(), row))
    if mode == 'sample':
        rows = random.Random(1).sample(rest, min(num, len(rest)))
    with open(cand, 'w') as f:
        f.writelines('%s\t%s\t%s\t%s\n' % (k, c, t, ','.join(map(str, r))) for k, c, t, r in rows)
    with open(cand + '.fps', 'w') as f:
        f.writelines(x + '\n' for x in fps)
    print(json.dumps(dict(selected=len(rows), other_skips=len(rest), fingerprints=len(fps))))


def enumerate_task(a):
    """rows of a task that are in no output: (task id, orbits, absent rows)"""
    tid, have, work, tab = a
    k, c, t, r, R, s, S = re.fullmatch(r'k(12|13)_(.+?)_t(\d+)_r(\d+)_(\d+)(?:_s(\d+)_(\d+))?', tid).groups(); cdir = os.path.join(tab[int(k)], c)
    import numpy as np, tempfile
    os.makedirs(work, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=work) as d:
        for f in os.listdir(cdir):
            if f.endswith('.bin') and not f.startswith('reps'):
                os.symlink(os.path.abspath(os.path.join(cdir, f)), os.path.join(d, f))
        here = os.path.dirname(os.path.abspath(__file__))
        if k == '13':
            cmd = [os.path.join(here, 'glueorb'), 'full2', r, R]; out = 'reps_%s.bin' % r
        else:
            H = json.load(open(os.path.join(cdir, 'info.json')))['H']
            cmd = [os.path.join(here, 'orb12'), 'full2', t, str(H), r, R]; out = 'reps_%s_%s.bin' % (t, r)
        subprocess.run(cmd, cwd=d, check=True, capture_output=True)
        rows = np.fromfile(os.path.join(d, out), dtype=np.uint16).reshape(-1, 15 if k == '13' else 14).tolist()
    if S:                                            # sub-chunk s of S (dworker.py): the rows i with i % S == s
        rows = rows[int(s)::int(S)]
    seen = set()
    for f in have:
        for l in open(f, errors='replace'):
            try:
                j = json.loads(l)
            except ValueError:
                continue
            if j.get('verdict') != 'error':
                seen.add(tuple(j['row']))
    return tid, len(rows), ['%s\t%s\t%s\t%s' % (k, c, t, ','.join(map(str, x))) for x in rows if tuple(x) not in seen]


def tasks(cand, work, t13, t12, procs, dirs):
    from multiprocessing import Pool
    done = set(); files = collections.defaultdict(list)
    for d in dirs:
        for f in glob.glob(os.path.join(d, '**', 'done', '*'), recursive=True):
            done.add(os.path.basename(f))
        for f in glob.glob(os.path.join(d, '**', '*.jsonl'), recursive=True):
            files[os.path.basename(f)[:-6]].append(f)
    n = short = absent = 0
    with Pool(procs) as p, open(cand, 'a') as f:
        for tid, m, lost in p.imap_unordered(enumerate_task, [(t, files[t], work, {13: t13, 12: t12}) for t in sorted(done)]):
            n += 1; short += bool(lost); absent += len(lost); f.writelines(l + '\n' for l in lost)
            if lost:
                print(tid, 'orbits', m, 'absent', len(lost), flush=True)
    print(json.dumps(dict(done_tasks=n, short=short, absent_rows=absent)))


def fingerprint(line):
    import drive, build, frames
    k, c, t, r = line.split('\t'); k = int(k); r = [int(x) for x in r.split(',')]
    C = drive.cls(k, os.path.join(TAB[k], c)); cand = C.cand if k == 13 else C.cand[int(t)]
    G, det = build.build(C.GC.tolist(), C.DC, [int(cand[s]) for s in r[:k]], r[k], k)
    try:
        d, _ = frames.scan(drive.dual_reduced(G))
        if det != 1 or not d['extremal']:
            return line, 'not-extremal'
    except subprocess.CalledProcessError as e:      # keep going; the row counts as lost and is reported
        print('scan failed', line, e, file=sys.stderr, flush=True); return line, 'scan-failed'
    return line, hashlib.sha256(json.dumps(d['hist0'], separators=(',', ':')).encode()).hexdigest()[:32]


def scan(cand, missing, t13, t12, procs):
    global TAB
    from multiprocessing import Pool
    TAB = {13: t13, 12: t12}; fps = {l.strip() for l in open(cand + '.fps')}; log = missing + '.log'
    done = dict(l.rstrip('\n').rsplit('\t', 1) for l in open(log) if l.endswith('\n')) if os.path.exists(log) else {}
    todo = [l.rstrip('\n') for l in open(cand)]; left = sorted(l for l in todo if l not in done)
    with Pool(procs) as p, open(log, 'a') as f:
        for line, fp in p.imap_unordered(fingerprint, left, chunksize=4):
            done[line] = fp; f.write(line + '\t' + fp + '\n'); f.flush()
    lost = [l for l in todo if done[l] not in fps]
    with open(missing, 'w') as f:
        f.writelines(l + '\n' for l in lost)
    print(json.dumps(dict(checked=len(todo), lost_orbits=len(lost), lost_lattices=len({done[l] for l in lost}),
                          failed=sum(done[l] in ('not-extremal', 'scan-failed') for l in todo))))


def reps(missing, out):
    import numpy as np
    g = collections.defaultdict(list); os.makedirs(out, exist_ok=True)
    for l in open(missing):
        k, c, t, r = l.rstrip('\n').split('\t'); g[k, c, t].append([int(x) for x in r.split(',')])
    for (k, c, t), rs in sorted(g.items()):
        p = os.path.join(out, '%s_%s_t%s.bin' % (k, c, t)); np.array(rs, dtype=np.uint16).tofile(p); print(p, len(rs))


if __name__ == '__main__':
    a = sys.argv[2:]
    if sys.argv[1] == 'select':
        mode, num = 'runs', 0
        if a[1] == '--all':
            mode = a.pop(1)[2:]
        elif a[1] == '--sample':
            a.pop(1); mode, num = 'sample', int(a.pop(1))
        select(a[0], a[1:], mode, num)
    elif sys.argv[1] == 'tasks':
        tasks(*a[:4], int(a[4]), a[5:])
    elif sys.argv[1] == 'scan':
        scan(*a[:4], int(a[4]) if len(a) > 4 else os.cpu_count())
    else:
        reps(*a[:2])
