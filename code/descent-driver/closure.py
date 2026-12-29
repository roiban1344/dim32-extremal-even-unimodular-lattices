"""Self-closure between descent rounds: tabulate the complement classes that workers queued (frames of scanned
lattices whose complement class has no table yet) and write the task list for their orbits.
Each queue line is {k, inv, gram, src}; a class is new if its invariant is in no table dir. For every new class the
table is built (tables12.py / tables13.py, one at a time: large groups need several GB) under OUT/tables1k/q<inv16>,
and plan-style tasks are written to OUT/tasks.tsv. The orbit estimate uses the number of distinct source lattices
that queued the class among SCANNED scanned lattices: est = N_LAT * hits / SCANNED (frames per lattice).
Then: pack OUT/tables1k into the next round's table tarballs, dassign.py OUT/tasks.tsv, launch.
usage: python3 closure.py 'QUEUE_GLOB' 'TABLES13' 'TABLES12' OUT SCANNED [TARGET=20000]"""
import collections, glob, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
N_LAT = 11044268 - 143329


def registered(pats):
    s = set()
    for k, pat in pats:
        for d in glob.glob(pat):
            f = os.path.join(d, 'info.json')
            if os.path.exists(f):
                s.add((k, json.load(open(f))['inv']))
    return s


def main(qglob, t13, t12, out, scanned, target=20000):
    scanned = int(scanned); target = int(target)
    reg = registered(((13, t13), (12, t12)))
    gram, src = {}, collections.defaultdict(set)
    for f in sorted(glob.glob(qglob, recursive=True)):
        for l in open(f):
            try: q = json.loads(l)
            except Exception: continue
            key = (int(q['k']), q['inv'])
            if key in reg:
                continue
            gram.setdefault(key, q['gram']); src[key].add(q.get('src'))
    os.makedirs(out, exist_ok=True); rows = []; built = []; failed = []
    env = dict(os.environ, PARI_STACK=os.environ.get('PARI_STACK_BUILD', '2e9'))
    for (k, inv), g in sorted(gram.items(), key=lambda kv: -len(src[kv[0]])):
        d = os.path.join(out, 'tables%d' % k, 'q' + inv[:16]); os.makedirs(os.path.dirname(d), exist_ok=True)
        if not os.path.exists(os.path.join(d, 'info.json')):
            gf = os.path.join(out, 'gram_%d_%s.json' % (k, inv[:16])); json.dump(g, open(gf, 'w'))
            p = subprocess.run([sys.executable, os.path.join(HERE, 'tables%d.py' % k), gf, d], env=env,
                               capture_output=True, text=True)
            if p.returncode or not os.path.exists(os.path.join(d, 'info.json')):
                failed.append(dict(k=k, inv=inv, err=p.stderr[-300:])); continue
        info = json.load(open(os.path.join(d, 'info.json')))
        if info['inv'] != inv:
            failed.append(dict(k=k, inv=inv, err='table invariant %s differs' % info['inv'])); continue
        built.append((k, inv))
        est = N_LAT * len(src[(k, inv)]) / max(scanned, 1)
        ts = [0] if k == 13 else info.get('tmax') or []
        for t in ts:                      # k=12 with no maximal t: every frame of this class extends, nothing to do
            R = max(1, int(est / len(ts) / target + 0.999))
            for r in range(R):
                rows.append(('k%d_q%s_t%d_r%d_%d' % (k, inv[:16], t, r, R), k, d, t, r, R, est / len(ts) / R))
    rows.sort(key=lambda r: -r[1])        # k=13 first, as in plan.py
    with open(os.path.join(out, 'tasks.tsv'), 'w') as f:
        f.write('# id\tk\tclassdir\tt\tr\tR\t(est orbits)\n')
        for r in rows:
            f.write('\t'.join(map(str, r[:6])) + '\t%.0f\n' % r[6])
    print(json.dumps(dict(new_classes=len(gram), built=len(built), failed=failed, tasks=len(rows),
                          est_orbits=round(sum(r[6] for r in rows)))))


if __name__ == '__main__':
    main(*sys.argv[1:])
