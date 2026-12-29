"""Does Aut L contain g with g^34 = -1 and characteristic polynomial Phi_68 (a Q(zeta_68)-structure, Quebbemann 1992)?
Enumerates Aut L from the generators of database-v2 (only for small groups). usage: order68.py DBDIR label ..."""
import sys, json, gzip, numpy as np, cypari2
pari = cypari2.Pari()
db = sys.argv[1]
idx = {a: (b, c) for a, b, c in (json.loads(l) for l in gzip.open(f'{db}/index.jsonl.gz', 'rt'))}
phi68 = pari('polcyclo(68)')
for lab in sys.argv[2:]:
    f, ln = idx[lab]
    row = next(json.loads(l) for i, l in enumerate(gzip.open(f'{db}/{f}', 'rt')) if i == ln)
    gens = [np.array(g, dtype=np.int64).reshape(32, 32) for g in row['generators']]
    I = np.eye(32, dtype=np.int64); seen = {I.tobytes()}; todo = [I]; els = [I]
    while todo:
        x = todo.pop()
        for g in gens:
            y = x @ g
            k = y.tobytes()
            if k not in seen: seen.add(k); todo.append(y); els.append(y)
    assert len(els) == row['label'].split('.')[1] and False or len(els) == int(lab.split('.')[1]), len(els)
    hits = 0
    for g in els:
        h = np.linalg.matrix_power(g, 34)
        if (h == -I).all():
            cp = pari.charpoly(pari.matrix(32, 32, [int(v) for v in g.flatten()]))
            if cp == phi68: hits += 1
    print(lab, 'order', len(els), 'elements with charpoly Phi68:', hits, flush=True)
