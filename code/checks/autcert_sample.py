"""Aut L = +-1 certificates (certify.c) on a uniform sample of the published rows with aut_order 2.

    python3 autcert_sample.py N SALT CERTIFY THREADS OUT.jsonl FILE...

Picks the N rows with aut_order 2 whose sha256(SALT + fingerprint) is smallest (the salt is fixed before the files
exist, so the pick is uniform and cannot be steered), writes their 32 x 32 Gram to CERTIFY one lattice per line, and
writes one line per row to OUT: label, fingerprint, certified, classes0, classes1, connected, t (seconds).
A summary on stderr. Exit 0 iff exactly N rows (N > 0) were picked, every one is certified, and CERTIFY ended without an
error."""
import gzip, hashlib, heapq, json, subprocess, sys, time

INDEX = [[max(i, j) * (max(i, j) + 1) // 2 + min(i, j) for j in range(32)] for i in range(32)]


def pick(n, salt, files):
    heap = []                                     # the n smallest keys, as (-key, line)
    for f in files:
        for line in gzip.open(f, 'rt'):
            if '"aut_order": 2,' not in line and '"aut_order":2,' not in line:
                continue
            row = json.loads(line)
            if row['aut_order'] != 2:
                continue
            key = hashlib.sha256((salt + row['fingerprint']).encode()).hexdigest()
            if len(heap) < n:
                heapq.heappush(heap, (-int(key, 16), line))
            elif -heap[0][0] > int(key, 16):
                heapq.heapreplace(heap, (-int(key, 16), line))
    return [json.loads(l) for _, l in sorted(heap, reverse=True)]


def main(n, salt, certify, threads, out, *files):
    n = int(n)
    if n <= 0:
        sys.exit('N must be positive')
    rows = pick(n, salt, files)
    if len(rows) != n:
        sys.exit(f'{n} rows asked for, but the files have only {len(rows)} rows with aut_order 2; nothing was checked')
    p = subprocess.Popen([certify, threads], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    ok = 0
    with open(out, 'w') as o:
        for row in rows:
            g = row['gram_lower']; t = time.time()
            p.stdin.write(' '.join(str(g[k]) for r in INDEX for k in r) + '\n'); p.stdin.flush()
            d = json.loads(p.stdout.readline())
            rec = {'label': row['label'], 'fingerprint': row['fingerprint'], 'certified': d['certified'],
                   'classes0': d['classes0'], 'classes1': d['classes1'], 'connected': d['connected'],
                   't': round(time.time() - t, 1)}
            ok += d['certified']
            o.write(json.dumps(rec) + '\n'); o.flush()
    p.stdin.close(); code = p.wait()
    print(json.dumps({'asked': n, 'rows': len(rows), 'certified': ok, 'salt': salt, 'certify_exit': code}), file=sys.stderr)
    return 0 if ok == n and code == 0 else 1


if __name__ == '__main__':
    sys.exit(main(*sys.argv[1:]))
