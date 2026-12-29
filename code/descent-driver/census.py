"""Complement-class census: for sample lattices (e.g. the P2 walk samples, which are close to uniform over the
Aut = +-1 classes), list every maximal 12- and 13-frame's complement invariant. Output per lattice:
{fp, kmax, f: [[k, inv12hex], ...]} and, the first time an invariant is seen in this run, its complement Gram.
The census gives (i) the complement classes to tabulate before the descent (fewer unrecorded frames later),
(ii) their frequencies, hence the orbit counts per class, for scheduling.
usage: python3 census.py IN.jsonl[.gz] OUT.jsonl [start stop]"""
import os
for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):   # one BLAS thread per worker: many workers per VM
    os.environ.setdefault(_v, '1')

import gzip, hashlib, json, os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import frames


def main(inp, out, a=0, b=None):
    op = gzip.open if inp.endswith('.gz') else open
    seen = set(); done = 0
    if os.path.exists(out):
        for l in open(out):
            try: r = json.loads(l)
            except Exception: continue
            done += 1; seen |= {i for _, i in r['f']}
    fo = open(out, 'a')
    for n, l in enumerate(op(inp, 'rt')):
        if n < a + done or (b is not None and n >= b):
            continue
        r = json.loads(l); G = np.array(json.loads(r['gram']) if isinstance(r['gram'], str) else r['gram'], dtype=np.int64)
        if G.size == 528:                                   # upper triangle, row by row
            U = np.zeros((32, 32), dtype=np.int64); U[np.triu_indices(32)] = G; G = U + U.T - np.diag(np.diag(U))
        G = G.reshape(32, 32); t0 = time.time()
        d, V = frames.scan(G); S = frames.Scan(G, V); f = []; grams = {}
        for x, m in d['top']:
            k = {66: 12, 78: 13}.get(m)
            if k is None:
                continue
            E = S.frame(x); inv = S.inv(E); f.append([k, inv])
            if inv not in seen:
                seen.add(inv); K = frames.complement(G, E); grams[inv] = (K.T @ G @ K).tolist()
        fp = hashlib.sha256(json.dumps(d['hist0'], separators=(',', ':')).encode()).hexdigest()[:32]
        fo.write(json.dumps(dict(n=n, fp=fp, kmax=max(frames.kof(m) for _, m in d['top']), f=f, grams=grams,
                                 t=round(time.time() - t0, 2))) + '\n'); fo.flush()


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(int(x) for x in sys.argv[3:5]))
