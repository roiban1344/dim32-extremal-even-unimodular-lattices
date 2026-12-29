# python3 pick.py K FILE... > sample.txt
# K rows of the files, each as its label and the 528 integers of gram_lower, on standard output. Reservoir sampling
# exactly as verify/kit.py --recompute K (random.Random(seed), n counted from 1).
import gzip, random, sys, json
k = int(sys.argv[1]); files = sys.argv[2:]
rng = random.Random(1); res = []; n = 0
for f in files:
    with gzip.open(f, 'rt') as fh:
        for line in fh:
            n += 1
            if len(res) < k: res.append(line)
            else:
                j = rng.randrange(n)
                if j < k: res[j] = line
print(n, file=sys.stderr)
for line in res:
    r = json.loads(line); print(r['label'], *r['gram_lower'])
