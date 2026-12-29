"""Recompute a (the frame distribution) of rows in the public format (extremal-lattices-dim32 data/README.md) with the
production full scanner, and compare it with the row.

    FP32=<scanner> python3 rescan.py [-j JOBS] [--every N] [--limit N] [--deadline EPOCH] OUT.jsonl FILE...

The scanner is the production one of descent-driver (fpwalsh8 on AVX-512 VPOPCNTDQ machines, else fp2all; build.sh
keeps fpwalsh8 only if it matches fp2all byte for byte). Input to it: the 32 x 32 Gram matrix built from gram_lower.
Its hist0 [[k(k-1)/2, a_k], ...] gives a_2.. and a_1 = 2422418400 - sum k a_k (as data/make_row.py).
One line per row to OUT: label, fingerprint, ok (a equal), t (scanner seconds); a summary with the driver's peak RSS
on stderr. Resumes: rows whose last line in OUT has ok = true are skipped; rows that differed or failed there are computed
again. --deadline: no row is started after that time (Unix seconds); OUT is flushed after every row. Reads only.
The summary has the numbers for all rows asked for (target: rows, ok, differ, error, not_done) and for this run. Exit
status: 0 if every row of the target is ok, 1 if one differs or failed or the target is empty, 2 if the only fault is
that rows were not done (deadline)."""
import gzip, json, os, resource, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED

NORM8_PAIRS = 2422418400
INDEX = [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(32)] for i in range(32)]
FP32 = os.environ.get('FP32', 'fpwalsh8')


def frame_distribution(hist0):
    count = {}
    for m, n in hist0:
        k = next(k for k in range(2, 33) if k * (k - 1) // 2 == m)
        count[k] = n
    count[1] = NORM8_PAIRS - sum(k * n for k, n in count.items())
    return [count.get(k, 0) for k in range(1, max(count) + 1)]


def one(line):
    row = json.loads(line)
    g = row['gram_lower']
    text = ''.join(' '.join(str(g[k]) for k in r) + '\n' for r in INDEX)
    t = time.time()
    p = subprocess.run([FP32, '1'], input=text, capture_output=True, text=True,
                       env=dict(os.environ, TOPMIN='66', OMP_NUM_THREADS='1', MINOUT='/dev/null'))
    t = time.time() - t
    if p.returncode != 0:
        return {'label': row['label'], 'fingerprint': row['fingerprint'], 'ok': False, 'error': p.stderr.strip()[-200:], 't': round(t, 3)}
    try:
        a = frame_distribution(json.loads(p.stdout)['hist0'])
    except (ValueError, KeyError, TypeError) as e:
        return {'label': row['label'], 'fingerprint': row['fingerprint'], 'ok': False,
                'error': f'scanner output: {type(e).__name__} {e}'[:200], 't': round(t, 3)}
    out = {'label': row['label'], 'fingerprint': row['fingerprint'], 'ok': a == row['a'], 't': round(t, 3)}
    if a != row['a']:
        out['a'] = a
    return out


def status(r):
    return 'ok' if r['ok'] else 'error' if 'error' in r else 'differ'


def main(args):
    jobs, every, limit, deadline = os.cpu_count() or 1, 1, None, None
    while args and args[0].startswith('-'):
        flag, value, args = args[0], int(args[1]), args[2:]
        if flag == '-j': jobs = value
        elif flag == '--every': every = value
        elif flag == '--limit': limit = value
        elif flag == '--deadline': deadline = value
    out, files = args[0], args[1:]
    state = {}                                    # fingerprint -> 'ok', 'differ' or 'error', from its last line in OUT
    if os.path.exists(out):
        for l in open(out):
            r = json.loads(l)
            state[r['fingerprint']] = status(r)
    target = {}                                   # the fingerprints of the rows asked for, as far as read

    def lines():
        n = taken = 0
        for name in files:
            with (gzip.open if name.endswith('.gz') else open)(name, 'rt') as f:
                for line in f:
                    n += 1
                    if (n - 1) % every:
                        continue
                    if limit is not None and taken >= limit:
                        return
                    taken += 1
                    fp = json.loads(line)['fingerprint']
                    target[fp] = None
                    if state.get(fp) != 'ok':
                        yield line

    t0, n, bad, rss = time.time(), 0, 0, []
    with open(out, 'a') as fo, ThreadPoolExecutor(jobs) as ex:
        it, running = lines(), set()
        while True:                               # at most 2 * jobs rows in flight: the input is streamed
            while len(running) < 2 * jobs and (deadline is None or time.time() < deadline):
                line = next(it, None)
                if line is None:
                    break
                running.add(ex.submit(one, line))
            if not running:
                break
            finished, running = wait(running, return_when=FIRST_COMPLETED)
            for fut in finished:
                r = fut.result()
                fo.write(json.dumps(r) + '\n')
                fo.flush()
                n += 1
                bad += not r['ok']
                state[r['fingerprint']] = status(r)
                if n % 500 == 0:
                    rss.append(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
                    print(f'[{time.time() - t0:.0f} s] {n} rows, {bad} differ, peak RSS {rss[-1] // 1024} MB',
                          file=sys.stderr, flush=True)
        for line in it:                           # after a deadline: only count the rest of the target
            pass
    count = {'rows': len(target), 'ok': 0, 'differ': 0, 'error': 0, 'not_done': 0}
    for fp in target:
        count[state.get(fp, 'not_done')] += 1
    print(json.dumps({'target': count, 'rows_this_run': n, 'not_ok_this_run': bad, 'seconds': round(time.time() - t0, 1),
                      'peak_rss_mb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss // 1024,
                      'rss_trace_mb': [x // 1024 for x in rss]}), file=sys.stderr)
    return 1 if count['differ'] or count['error'] or not target else 2 if count['not_done'] else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
