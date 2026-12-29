"""Summary of the clean-up walk (Q004). Reads every w*.jsonl / c*.jsonl (batch lines) and t0-*.jsonl / t*.jsonl
(samples without a frame the descent builds from) under the given directories (e.g. synced copies of s3 out/<run>/).
  python3 collect.py [--s-fp s-fp-143329.jsonl.gz] [--known FPS.txt] [--out found.jsonl] DIR...
Prints JSON: steps (warns when one walk, tag and seed, is in two files: copies of the same VM), samples proven to be built by the descent (t1), samples not built (t0), their distinct
fingerprints (sha256 of hist0, as everywhere), how many of those are S lattices, how many are in --known (one
fingerprint per line, e.g. the descent's), and the new ones. --out writes one row per new distinct lattice (fp, gram,
hist0, odd, seed, step). The clean-up is complete when the new ones reach d (cleanup/README.md 3.2)."""
import argparse, glob, gzip, hashlib, json, os, sys


def fp(hist0):
    return hashlib.sha256(json.dumps(hist0, separators=(',', ':')).encode()).hexdigest()[:32]


def rows(path):
    for line in open(path):
        try:
            yield json.loads(line)
        except ValueError:
            pass   # a torn last line of a copy taken while the walker wrote


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('dirs', nargs='+'); ap.add_argument('--s-fp'); ap.add_argument('--known'); ap.add_argument('--out')
    a = ap.parse_args()
    # 12-27: a run without the S fingerprints called five S lattices "new" (in_S 0 meant "not checked"); S is now required
    a.s_fp = a.s_fp or next((x for x in (os.environ.get('S_FP'),) if x and os.path.exists(x)), None)
    if not a.s_fp:
        sys.exit('collect.py: the S fingerprints are needed (--s-fp or S_FP): without them every S lattice counts as new')
    S = {json.loads(l)['fp'] for l in gzip.open(a.s_fp, 'rt')}
    assert len(S) == 143329, len(S)
    known = set(open(a.known).read().split()) if a.known else set()
    steps = t1 = t0 = 0; found = {}; streams = {}; dup = []
    for d in a.dirs:
        for f in glob.glob(os.path.join(d, '**', '*.jsonl'), recursive=True):
            b = os.path.basename(f)
            if b.startswith('t0-') or (b.startswith('t') and b[1:-6].isdigit()):
                for r in rows(f):
                    t0 += 1; found.setdefault(fp(r['hist0']), r)
            elif b.startswith('w') or (b.startswith('c') and b[1:-6].isdigit()):
                key = None
                for r in rows(f):
                    t1 += r['t1']; steps += r['n']; key = (r.get('tag'), r.get('seed'))
                if key is not None:
                    if key in streams:
                        dup.append([*key, streams[key], f])
                    streams[key] = f
    new = {k: r for k, r in found.items() if k not in S and k not in known}
    print(json.dumps({'steps': steps, 't1': t1, 't0_samples': t0, 't0_distinct': len(found),
                      'in_S': sum(k in S for k in found), 'in_known': sum(k in known for k in found), 'new': len(new),
                      'duplicate_streams': dup}))
    if dup:   # two files of the same walk (tag, seed): its steps are counted twice and the sample count is too high
        print(f'WARNING: {len(dup)} walks appear in more than one file; count each once', file=sys.stderr)
    if a.out:
        with open(a.out, 'w') as o:
            for k, r in sorted(new.items()):
                o.write(json.dumps({'fp': k, **{x: r.get(x) for x in ('seed', 'step', 'hist0', 'odd', 'gram')}}) + '\n')


if __name__ == '__main__':
    main()
