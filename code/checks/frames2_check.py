"""Recompute the frame distribution a of published rows with framepairs (independent of the production scanners) and
compare it with the row's a.

  python3 -I frames2_check.py -j JOBS [--bin ./framepairs] [--deadline UNIX] [--skip N] [--take N] OUT.jsonl ROWS.jsonl[.gz] ...

Rows are read in order. Rows skip..skip+take-1 (0-based, over all input files) are checked; with --resume, labels
whose last line in OUT has ok = true are skipped, and rows that differed or failed there are computed again. One framepairs process per job, each fed one row at a time, so a row is never split.
OUT gets one line per row: {"label", "ok", "n4", "s2", "s3"} plus "a" when it differs and "error" on failure, where
s2 = sum C(k,2) a_k and s3 = sum C(k,3) a_k of the recomputed a (the same for every row: 1,485,507,600 and 648,842,400).
The summary on stderr has the numbers for all rows asked for (target: rows, ok, differ, error, not_done) and for this run.
Exit status: 0 if every row of the target is ok, 1 if one differs or failed or the target is empty, 2 if the only fault
is that rows were not done (deadline). Standard library only.
"""
import argparse, gzip, json, os, subprocess, sys, time
from math import comb

NORM8_PAIRS = 2422418400


def rows(paths, skip, take):
    n = 0
    for p in paths:
        f = gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
        with f:
            for line in f:
                if n >= skip and (take is None or n < skip + take):
                    yield line
                n += 1
                if take is not None and n >= skip + take:
                    return


def status(r):
    return 'ok' if r['ok'] else 'error' if 'error' in r else 'differ'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('inputs', nargs='+')
    ap.add_argument('-j', type=int, default=os.cpu_count())
    ap.add_argument('--bin', default=os.path.join(os.path.dirname(os.path.abspath(__file__)), 'framepairs'))
    ap.add_argument('--deadline', type=float, default=0)
    ap.add_argument('--skip', type=int, default=0); ap.add_argument('--take', type=int, default=None)
    ap.add_argument('--resume', action='store_true')
    a = ap.parse_args()
    state = {}                                  # label -> 'ok', 'differ' or 'error', from its last line in OUT
    target = {}                                 # the labels of the rows asked for, as far as read
    if a.resume and os.path.exists(a.out):
        for line in open(a.out):
            try:
                r = json.loads(line)
                state[r['label']] = status(r)
            except (ValueError, KeyError):
                pass
    out = open(a.out, 'a')
    procs = [subprocess.Popen([a.bin], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
             for _ in range(a.j)]
    busy = {}                                   # process index -> (label, a, start time)
    free = list(range(a.j))
    src = rows(a.inputs, a.skip, a.take)
    stats = {'rows': 0, 'ok': 0, 'differ': 0, 'error': 0}
    import selectors
    sel = selectors.DefaultSelector()
    for i, p in enumerate(procs):
        sel.register(p.stdout, selectors.EVENT_READ, i)
    exhausted = False
    while True:
        while free and not exhausted:
            if a.deadline and time.time() > a.deadline:
                exhausted = True; break
            line = next(src, None)
            if line is None:
                exhausted = True; break
            r = json.loads(line)
            target[r['label']] = None
            if state.get(r['label']) == 'ok':
                continue
            i = free.pop()
            procs[i].stdin.write(r['label'] + ' ' + ' '.join(map(str, r['gram_lower'])) + '\n')
            procs[i].stdin.flush()
            busy[i] = (r['label'], r['a'], time.time())
        if not busy:
            break
        for key, _ in sel.select():
            i = key.data
            got = procs[i].stdout.readline().split()
            label, want, t0 = busy.pop(i)
            free.append(i)
            rec = {'label': label, 't': round(time.time() - t0, 3)}
            if not got or got[0] != label:
                rec.update(ok=False, error='no output' if not got else 'label ' + got[0])
                stats['error'] += 1
                out.write(json.dumps(rec) + '\n'); out.flush()
                sys.exit(f'framepairs failed on {label}')
            if got[1] == 'error':
                rec.update(ok=False, error=' '.join(got[2:])); stats['error'] += 1
            else:
                av = [int(x) for x in got[2:]]
                rec['n4'] = int(got[1])
                rec['s2'] = sum(comb(k, 2) * n for k, n in enumerate(av, 1))
                rec['s3'] = sum(comb(k, 3) * n for k, n in enumerate(av, 1))
                rec['ok'] = av == want
                if not rec['ok']:
                    rec['a'] = av; stats['differ'] += 1
                else:
                    stats['ok'] += 1
            stats['rows'] += 1
            state[label] = status(rec)
            out.write(json.dumps(rec) + '\n'); out.flush()
    for p in procs:
        p.stdin.close(); p.wait()
    for line in src:                            # after a deadline: only count the rest of the target
        target[json.loads(line)['label']] = None
    count = {'rows': len(target), 'ok': 0, 'differ': 0, 'error': 0, 'not_done': 0}
    for label in target:
        count[state.get(label, 'not_done')] += 1
    print(json.dumps({'target': count, 'this_run': stats}), file=sys.stderr)
    sys.exit(1 if count['differ'] or count['error'] or not target else 2 if count['not_done'] else 0)


if __name__ == '__main__':
    main()
