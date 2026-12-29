"""Leak recovery on one VM (12-27, stage 1): scan the candidate skip rows, keep those whose lattice is in no output,
and run them again with RECHECK=1 drive.py, in the production output form. Run by cloud/aws/recover_ud.sh.
usage: python3 recover_vm.py WORK CAND.tsv FPS KNOWN.tsv BASE NPROC
  CAND.tsv   candidate rows to scan (lines: k class t row, as recheck.py select writes them)
  FPS        fingerprints of every output of both clouds (32 hex a line)
  KNOWN.tsv  rows already known to be lost (driven without a scan); may be empty
  BASE       first worker number: worker i of this VM writes WORK/out/out<BASE+i>/ and records as <run>-<BASE+i>
             (env RUN, default recover-2)
Steps (each resumable): WORK/scan.log (row, fingerprint) -> WORK/lost.tsv -> WORK/out/out<j>/k13_<class>_t0_recover.jsonl
(+ .queue.jsonl) and WORK/out/records/<part>/<run>-<j>.txt. Only task outputs go under out/ (audit.py reads them)."""
import collections, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def scan(work, cand, procs):
    import recheck
    from multiprocessing import Pool
    recheck.TAB = {13: os.path.join(work, 'tables13'), 12: os.path.join(work, 'tables12')}
    log = os.path.join(work, 'scan.log')
    done = {l.rstrip('\n').rsplit('\t', 1)[0] for l in open(log) if l.endswith('\n')} if os.path.exists(log) else set()
    todo = [l.rstrip('\n') for l in open(cand) if l.strip() and l.rstrip('\n') not in done]
    print('scan todo', len(todo), 'done', len(done), flush=True)
    with Pool(procs) as p, open(log, 'a') as f:
        for line, fp in p.imap_unordered(recheck.fingerprint, todo, chunksize=4):
            f.write(line + '\t' + fp + '\n'); f.flush()
    return log


def lost_rows(log, fps, known):
    have = {l.strip() for l in open(fps)}
    res = {}
    for l in open(log):
        if l.endswith('\n'):
            a, fp = l.rstrip('\n').rsplit('\t', 1)
            res[a] = fp
    lost = sorted({a for a, fp in res.items() if fp not in have} | {l.rstrip('\n') for l in open(known) if l.strip()})
    bad = sum(fp in ('not-extremal', 'scan-failed') for fp in res.values())
    print('scanned', len(res), 'lost', len(lost), 'failed', bad, flush=True)
    return lost


def drive(work, lost, base, procs, tables13, tables12):
    import numpy as np
    run = os.environ.get('RUN', 'recover-2'); g = collections.defaultdict(list)
    for l in lost:
        k, c, t, r = l.split('\t')
        assert k == '13' and t == '0', l
        g[c].append([int(x) for x in r.split(',')])
    ps = []
    for i in range(procs):
        j = base + i; od = os.path.join(work, 'out', 'out%d' % j); rd = os.path.join(work, 'rr', str(j))
        os.makedirs(od, exist_ok=True); os.makedirs(rd, exist_ok=True); files = []
        for c, rows in sorted(g.items()):
            mine = rows[i::procs]
            if mine:
                f = os.path.join(rd, c + '.bin'); np.array(mine, dtype=np.uint16).tofile(f); files.append((c, f))
        env = dict(os.environ, RECHECK='1', TABLES13=tables13 + '/*', TABLES12=tables12 + '/*', WORKER='%s-%d' % (run, j),
                   RECORDS=os.path.join(work, 'out', 'records'), OMP_NUM_THREADS='1', PARI_STACK='5e8')
        cmd = ' ; '.join('python3 %s 13 %s/%s 0 %s/k13_%s_t0_recover.jsonl %s >> %s/summary-%d.jsonl 2>> %s/err-%d.log'
                         % (os.path.join(HERE, 'drive.py'), tables13, c, od, c, f, work, j, work, j) for c, f in files)
        if cmd:
            ps.append(subprocess.Popen(['bash', '-c', cmd], env=env))
    for p in ps:
        p.wait()


if __name__ == '__main__':
    work, cand, fps, known, base, procs = sys.argv[1:7]; procs = int(procs)
    log = scan(work, cand, procs)
    lost = lost_rows(log, fps, known)
    open(os.path.join(work, 'lost.tsv'), 'w').writelines(l + '\n' for l in lost)
    drive(work, lost, int(base), procs, os.path.join(work, 'tables13'), os.path.join(work, 'tables12'))
    print('end', flush=True)
