"""The fingerprints of the AWS final run (merge.py AWS_FPS), when its index.npz was not uploaded: the union of
  - ALL1: s3 audit/dcount/all-1.txt.gz (descent-audit dcount fpdump.py over prod/out/ on 12-27 11:00 JST, one fp a line)
  - RECOVER2: dirs holding prod/out/recover-2/ (k1*_recover.jsonl, written after all-1)
  - the CONFIG's Gram files and S fingerprints (final-config.json, paths given here as local copies)
merge.py accepts the result only if its size equals the run's reps.json distinct.

  awsfps.py OUT ALL1 RECOVER2_DIR GRAM... -- SFP"""
import glob, gzip, json, os, sys

a = sys.argv[1:]; out, all1, rec2 = a[0], a[1], a[2]; i = a.index('--'); grams, sfp = a[3:i], a[i + 1]
F = set(l.strip() for l in gzip.open(all1, 'rt') if l.strip())
n1 = len(F)
for p in glob.glob(os.path.join(rec2, '**', 'k1*.jsonl'), recursive=True):
    for l in open(p, 'rb'):
        if b'"fp"' in l:
            x = json.loads(l)
            if x.get('verdict') not in ('skip', 'bad') and x.get('det') == 1 and x.get('extremal'):
                F.add(x['fp'])
n2 = len(F)
for g in grams:
    for l in (gzip.open(g, 'rt') if g.endswith('.gz') else open(g)):
        F.add(json.loads(l)['fp'])
n3 = len(F)
for l in gzip.open(sfp, 'rt'):
    F.add(json.loads(l)['fp'])
open(out, 'w').write(''.join(f + '\n' for f in sorted(F)))
print(json.dumps(dict(all1=n1, with_recover2=n2, with_gram=n3, total=len(F))))
