"""P1 job: fingerprints (hist0) and k>=12 frames (top) of the 143,329 lattices of S (database-v2).
Usage: python3 sfp.py DBDIR OUTDIR SHARD NSHARDS
Takes every NSHARDS-th lattice (in the order of MANIFEST.json files, then lines) starting at SHARD and appends one JSON
line per lattice to OUTDIR/s<SHARD>.jsonl: label, fp (sha256 of hist0, first 32 hex, as worker.py), hist0, top, times.
Resumes: labels already in the output file are skipped. One process per vCPU; fp32v2 runs single-threaded.
With env PRIOR=DIR, every label found in DIR/**/*.jsonl (earlier runs, any shard layout) is skipped as well, and the
remaining lattices are split by their rank among the remaining ones, so a new machine shape can continue a run."""
import glob, gzip, hashlib, json, os, subprocess, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'enum-trivial'))
import nb  # noqa: E402

FP32 = os.environ.get('FP32', os.path.join(HERE, 'fp32v2'))
# fp32v2 stops with status 2 when a class count overflows its uint8 table (frames with k >= 23, only in large Aut);
# then the uint16 fptop.c (same hist0 and top) is used for that lattice
FALLBACK = os.environ.get('FP32_FALLBACK', os.path.join(HERE, 'fptop'))


def rows(dbdir):
    man = json.load(open(os.path.join(dbdir, 'MANIFEST.json')))
    files = sorted(f for f in (man['files'] if isinstance(man, dict) and 'files' in man else man)
                   if str(f).endswith('.jsonl.gz') and not str(f).startswith('index'))
    for f in files:
        with gzip.open(os.path.join(dbdir, f), 'rt') as fh:
            for line in fh:
                yield line


def from_upper(u):
    G = np.zeros((32, 32), dtype=np.int64); k = 0
    for i in range(32):
        for j in range(i, 32):
            G[i, j] = G[j, i] = u[k]; k += 1
    return G


def main(dbdir, outdir, shard, nshards):
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f's{shard}.jsonl')
    done = set()
    if os.path.exists(path):
        for l in open(path):
            try:
                done.add(json.loads(l)['label'])
            except ValueError:
                pass  # torn last line after a preemption
    prior = os.environ.get('PRIOR')
    if prior:
        for f in glob.glob(os.path.join(prior, '**', '*.jsonl'), recursive=True):
            for l in open(f):
                try:
                    done.add(json.loads(l)['label'])
                except (ValueError, KeyError):
                    pass
    env = dict(os.environ, TOPMIN=os.environ.get('TOPMIN', '66'))
    with open(path, 'a') as out:
        j = 0
        for i, line in enumerate(rows(dbdir)):
            if not prior and i % nshards != shard:
                continue
            r = json.loads(line)
            if r['label'] in done:
                continue
            if prior:
                j += 1
                if (j - 1) % nshards != shard:
                    continue
            t0 = time.time()
            G = nb.reduce_for_enum(from_upper(r['gram']))
            t1 = time.time()
            s = '\n'.join(' '.join(map(str, row)) for row in G)
            p = subprocess.run([FP32, '1'], input=s, capture_output=True, text=True, env=env)
            fb = p.returncode == 2
            if fb:
                p = subprocess.run([FALLBACK, '1'], input=s, capture_output=True, text=True, env=env)
            p.check_returncode()
            fp = json.loads(p.stdout)
            if not fp['extremal']:
                raise RuntimeError('non-extremal lattice in S: ' + r['label'])
            h = json.dumps(fp['hist0'], separators=(',', ':'))
            out.write(json.dumps({'label': r['label'], 'fp': hashlib.sha256(h.encode()).hexdigest()[:32],
                                  'hist0': fp['hist0'], 'top': fp['top'], 't_red': round(t1 - t0, 3),
                                  't_enum': fp['t_enum'], 't_xor': fp['t_xor'], 't': round(time.time() - t0, 3),
                                  'fallback': fb},
                                 separators=(',', ':')) + '\n')
            out.flush()


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
