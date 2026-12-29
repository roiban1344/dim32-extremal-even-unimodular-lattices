"""Aggregate descent outputs (dworker OUT dirs, any number of workers and clouds) for the hourly ledger and the end:
distinct fingerprints, scans, skips, repeated scans of one lattice (waste), verdicts, queued classes.
usage: python3 collect.py 'OUT_GLOB/*.jsonl' [S_FP.jsonl.gz]"""
import collections, glob, gzip, json, sys


def main(pat, sfp=None):
    seen = collections.Counter(); st = collections.Counter(); kmax = collections.Counter(); queued = set()
    for f in glob.glob(pat):
        if f.endswith('.queue.jsonl'):
            for l in open(f):
                try: q = json.loads(l); queued.add((q['k'], q['inv']))
                except Exception: pass
            continue
        for l in open(f):
            try: r = json.loads(l)
            except Exception: continue
            if r.get("verdict") == "error":
                continue   # tried again later (drive.py)
            st[r.get('verdict')] += 1
            if 'fp' in r:
                seen[r['fp']] += 1; kmax[r['kmax']] += 1
    S = set()
    if sfp:
        S = {json.loads(l)['fp'] for l in gzip.open(sfp, 'rt')}
    scans = sum(seen.values()); out = dict(scans=scans, distinct=len(seen), repeated_scans=scans - len(seen),
        waste=round((scans - len(seen)) / max(scans, 1), 4), in_S=len(set(seen) & S), verdicts=dict(st),
        kmax=dict(sorted(kmax.items())), queued_classes=len(queued))
    print(json.dumps(out))


if __name__ == '__main__':
    main(*sys.argv[1:3])
