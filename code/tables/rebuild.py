"""Rebuild the complement-class tables that the descent used, from the Gram matrices in classes-k13.jsonl and
classes-k12.jsonl, and compare them with the production tables.

  python3 tables/rebuild.py OUT [--k 12|13] [--only NAME,...] [--max-order N]

Writes OUT/tables13/<name>/ and OUT/tables12/<name>/ (the layout drive.py reads: TABLES13='OUT/tables13/*',
TABLES12='OUT/tables12/*'), one class at a time with descent-driver/tables13.py or tables12.py. A class whose
directory already has info.json is not built again. For each class the invariant of the new table must equal the
listed one, and where the line lists the SHA-256 of the production files ("files"), every file must match byte for
byte. Lines with "files": null are the 48 k=12 classes added to the tables during the run (self-closure); their
production tables were not kept with these hashes, so only the invariant is compared. Prints one JSON line per class
and a summary; exit status 1 if any class differs or fails."""
import argparse, hashlib, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
DRIVER = os.path.join(HERE, '..', 'descent-driver')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('--k', type=int, choices=(12, 13))
    ap.add_argument('--only', help='comma-separated class names'); ap.add_argument('--max-order', type=int)
    a = ap.parse_args()
    only = set(a.only.split(',')) if a.only else None
    bad = 0; n = 0
    for k in (13, 12):
        if a.k and a.k != k:
            continue
        for line in open(os.path.join(HERE, 'classes-k%d.jsonl' % k)):
            c = json.loads(line)
            if only and c['name'] not in only:
                continue
            if a.max_order and c['order'] and c['order'] > a.max_order:
                continue
            d = os.path.join(a.out, 'tables%d' % k, c['name']); os.makedirs(os.path.dirname(d), exist_ok=True)
            t0 = time.time(); r = dict(k=k, name=c['name'], order=c['order'])
            if not os.path.exists(os.path.join(d, 'info.json')):
                g = d + '.gram.json'; json.dump(c['gram'], open(g, 'w'))
                env = dict(os.environ, PARI_STACK=os.environ.get('PARI_STACK', '2e9'))
                p = subprocess.run([sys.executable, os.path.join(DRIVER, 'tables%d.py' % k), g, d], env=env,
                                   capture_output=True, text=True)
                os.remove(g)
                if p.returncode:
                    r.update(ok=False, err=p.stderr.strip()[-300:]); bad += 1; n += 1; print(json.dumps(r), flush=True); continue
            info = json.load(open(os.path.join(d, 'info.json')))
            ok = info['inv'] == c['inv']
            if c['files']:
                diff = [f for f, h in c['files'].items() if not os.path.exists(os.path.join(d, f))
                        or hashlib.sha256(open(os.path.join(d, f), 'rb').read()).hexdigest() != h]
                ok &= not diff; r['files_checked'] = len(c['files'])
                if diff:
                    r['differ'] = diff
            r.update(ok=ok, seconds=round(time.time() - t0, 1)); bad += not ok; n += 1
            print(json.dumps(r), flush=True)
    print(json.dumps(dict(classes=n, failed=bad)))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
