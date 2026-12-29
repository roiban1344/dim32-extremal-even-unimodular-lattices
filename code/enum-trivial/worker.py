"""Cloud worker: one walker per process. Appends one JSON line per accepted sample to OUTDIR/w<seed>.jsonl
(fp = sha256 of hist0, first 32 hex; gram = upper triangle 528 ints). Resumes from the last line of its file.
Usage: START_JSONL=... python3 worker.py OUTDIR SEED [BURNIN]
Run one process per core (fp32 with 1 thread). Upload OUTDIR to storage periodically (e.g. gsutil -m rsync)."""
import hashlib, json, os, random, subprocess, sys, time
import numpy as np
import nb

HERE = os.path.dirname(os.path.abspath(__file__))
# fp32v2 (2026-12-24) gives the same hist0 as fp32 about 1.6x faster; fall back to fp32 if it is not built
FP32 = os.environ.get('FP32', os.path.join(HERE, 'fp32v2') if os.path.exists(os.path.join(HERE, 'fp32v2')) else os.path.join(HERE, 'fp32'))


# fp32v2 exits 2 when a class count overflows its uint8 table (frames with k >= 23, large Aut only); then the uint16
# fptop (built with -DTOPM=66, same hist0 and top) is used for that lattice
FALLBACK = os.environ.get('FP32_FALLBACK', os.path.join(HERE, '..', 'cloud', 'fptop'))


def fingerprint(G):
    s = '\n'.join(' '.join(map(str, r)) for r in G)
    p = subprocess.run([FP32, '1'], input=s, capture_output=True, text=True)
    if p.returncode == 2 and os.path.exists(FALLBACK):
        p = subprocess.run([FALLBACK, '1'], input=s, capture_output=True, text=True)
    p.check_returncode()
    r = json.loads(p.stdout)
    if not r['extremal']:
        raise RuntimeError('non-extremal lattice reached')
    h = json.dumps(r['hist0'], separators=(',', ':'))
    return hashlib.sha256(h.encode()).hexdigest()[:32], r


def upper(G):
    return [int(G[i, j]) for i in range(32) for j in range(i, 32)]


def from_upper(u):
    G = np.zeros((32, 32), dtype=np.int64); k = 0
    for i in range(32):
        for j in range(i, 32):
            G[i, j] = G[j, i] = u[k]; k += 1
    return G


def main(outdir, seed, burnin=20):
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, f'w{seed}.jsonl')
    step = 0; G = None
    if os.path.exists(path):
        last = None
        good = []
        for line in open(path):
            try:
                last = json.loads(line); good.append(line.rstrip("\n") + "\n")
            except ValueError:
                pass   # torn line from a copy taken while the walker was writing
        if last:
            open(path, 'w').writelines(good)
            r = last; step = r['step'] + 1; G = from_upper(r['gram'])
    if G is None:
        G = nb.lll(nb.load_start())
        rng0 = random.Random(f'burn-{seed}')
        for _ in range(burnin):
            G, _ = nb.random_step(G, rng0)
    max_steps = int(os.environ.get('MAX_STEPS', '0'))   # 0: run until stopped
    # CHUNK=n: exit with status 3 after n new steps, so that a wrapper restarts the process (memory grows over hours)
    chunk = int(os.environ.get('CHUNK', '0')); stop = step + chunk if chunk else None
    with open(path, 'a') as out:
        while not max_steps or step < max_steps:
            if stop is not None and step >= stop:
                sys.exit(3)
            rng = random.Random(f'w{seed}-s{step}')     # step s is replayable from the lattice of step s-1
            t0 = time.time()
            G, tries = nb.random_step(G, rng)
            G = nb.reduce_for_enum(G, 10, f'r{seed}-s{step}')   # same lattice, smaller enumeration tree
            fp, r = fingerprint(G)
            out.write(json.dumps({'step': step, 'fp': fp, 'hist0': r['hist0'], 'top': r.get('top', []), 'tries': tries,
                                  'sec': round(time.time() - t0, 3), 'gram': upper(G)}, separators=(',', ':')) + '\n')
            out.flush(); step += 1


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 20)
