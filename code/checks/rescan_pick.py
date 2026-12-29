"""A uniform sample of rows of the published list, fixed in advance: the N rows whose sha256(SALT + fingerprint) is
smallest (the fingerprint, not the label: it is fixed before the labels are given, and unique in the list).

    python3 rescan_pick.py N SALT OUT.jsonl.gz FILE...

The rows are written in increasing order of the hash, so every prefix of OUT is again a uniform sample (a run that
stops at its deadline has still checked a uniform sample). The salt is fixed before the files exist (rescan-1)."""
import gzip, hashlib, heapq, json, sys


def main(n, salt, out, files):
    heap = []                                     # max-heap of the n smallest: (-hash, line)
    rows = 0
    for name in files:
        with (gzip.open if name.endswith('.gz') else open)(name, 'rt') as f:
            for line in f:
                rows += 1
                i = line.find('"fingerprint":"')
                fp = line[i + 15:i + 47] if i >= 0 else json.loads(line)['fingerprint']
                h = hashlib.sha256((salt + fp).encode()).digest()[:8]
                key = -int.from_bytes(h, 'big')
                if len(heap) < n:
                    heapq.heappush(heap, (key, line))
                elif key > heap[0][0]:
                    heapq.heapreplace(heap, (key, line))
    chosen = sorted(heap, reverse=True)
    with gzip.open(out, 'wt') as fo:
        for _, line in chosen:
            fo.write(line if line.endswith('\n') else line + '\n')
    print(json.dumps({'rows_read': rows, 'picked': len(chosen), 'salt': salt}))


if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4:])
