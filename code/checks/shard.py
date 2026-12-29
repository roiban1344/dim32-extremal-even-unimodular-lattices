"""Split the published rows into S shards, each shard a uniform random subset.

  python3 -I shard.py S OUTDIR lattices-00.jsonl.gz ... lattices-13.jsonl.gz

Row r goes to shard int(sha256(label)[:8], 16) % S. A shard keeps only label, a and gram_lower (what frames2_check.py reads),
as OUTDIR/shard-SSSS.jsonl.gz, one gzip member per input file (a concatenation of gzip members is one gzip file).
Writes OUTDIR/shards.json: per shard the row count; plus the total. Standard library only.
"""
import gzip, hashlib, json, os, sys
from multiprocessing import Pool


def one(args):
    S, out, i, path = args
    fs = [gzip.open(os.path.join(out, f'part-{i:02d}-{s:04d}.gz'), 'wt', compresslevel=6) for s in range(S)]
    cnt = [0] * S
    with gzip.open(path, 'rt') as f:
        for line in f:
            r = json.loads(line)
            s = int(hashlib.sha256(r['label'].encode()).hexdigest()[:8], 16) % S
            fs[s].write(json.dumps({'label': r['label'], 'a': r['a'], 'gram_lower': r['gram_lower']}, separators=(',', ':')) + '\n')
            cnt[s] += 1
    for f in fs:
        f.close()
    return i, cnt


def main():
    S, out, paths = int(sys.argv[1]), sys.argv[2], sys.argv[3:]
    os.makedirs(out, exist_ok=True)
    total = [0] * S
    with Pool(min(len(paths), os.cpu_count())) as p:
        for i, cnt in p.imap_unordered(one, [(S, out, i, q) for i, q in enumerate(paths)]):
            total = [a + b for a, b in zip(total, cnt)]
            print('done', paths[i], sum(cnt), flush=True)
    for s in range(S):
        with open(os.path.join(out, f'shard-{s:04d}.jsonl.gz'), 'wb') as g:
            for i in range(len(paths)):
                part = os.path.join(out, f'part-{i:02d}-{s:04d}.gz')
                with open(part, 'rb') as f:
                    g.write(f.read())
                os.remove(part)
    json.dump({'shards': S, 'rows': sum(total), 'per_shard': total, 'inputs': [os.path.basename(q) for q in paths]},
              open(os.path.join(out, 'shards.json'), 'w'))
    print('rows', sum(total), 'min', min(total), 'max', max(total))


if __name__ == '__main__':
    main()
