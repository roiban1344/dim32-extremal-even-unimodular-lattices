"""Make the task list for the descent from the class tables and a census summary.
orbits(C) ~ N_LAT * (frames of class C per census lattice): one orbit per (L, maximal frame), Aut(L) = +-1 for almost
all L. Each class is cut (glueorb/orb12 full2, by the first two elements) into enough slices that one slice is about
TARGET orbits. k=13 classes come first: their scans record the 12-frames too, so most k=12 orbits are skipped later.
usage: python3 plan.py CENSUS_GLOB 'TABLES13' 'TABLES12' OUT.tsv [TARGET]"""
import collections, glob, gzip, json, os, sys
N_LAT = 11044268 - 143329


def census_counts(pattern):
    c = collections.Counter(); n = 0
    for f in sorted(glob.glob(pattern)):
        op = gzip.open if f.endswith('.gz') else open
        for l in op(f, 'rt'):
            try: r = json.loads(l)
            except Exception: continue
            n += 1; c.update((k, inv) for k, inv in r['f'])
    return c, n


def main(cpat, t13, t12, out, target=20000):
    c, n = census_counts(cpat); target = int(target); rows = []; miss = collections.Counter()
    for k, pat in ((13, t13), (12, t12)):
        for d in sorted(glob.glob(pat)):
            if not os.path.exists(os.path.join(d, 'info.json')):
                continue
            info = json.load(open(os.path.join(d, 'info.json')))
            est = N_LAT * c.get((k, info['inv']), 0.5) / max(n, 1)       # unseen in the census: half a frame
            ts = [0] if k == 13 else info.get('tmax') or [t for t, _ in info['orbits']]
            for t in ts:
                R = max(1, int(est / len(ts) / target + 0.999))
                for r in range(R):
                    rows.append(('k%d_%s_t%d_r%d_%d' % (k, os.path.basename(d), t, r, R), k, d, t, r, R, est / len(ts) / R))
    reg = {(k, json.load(open(os.path.join(d, 'info.json')))['inv']) for k, pat in ((13, t13), (12, t12))
           for d in glob.glob(pat) if os.path.exists(os.path.join(d, 'info.json'))}
    for key, v in c.items():
        if key not in reg:
            miss[key[0]] += v
    with open(out, 'w') as f:
        f.write('# id\tk\tclassdir\tt\tr\tR\t(est orbits)\n')
        for row in rows:
            f.write('\t'.join(map(str, row[:6])) + '\t%.0f\n' % row[6])
    tot = sum(r[6] for r in rows)
    print(json.dumps(dict(census_lattices=n, tasks=len(rows), est_orbits=round(tot), untabulated_frames_per_lattice=
                          {k: round(v / max(n, 1), 3) for k, v in miss.items()})))


if __name__ == '__main__':
    main(*sys.argv[1:6])
