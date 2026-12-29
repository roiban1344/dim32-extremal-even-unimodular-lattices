"""Record store of (complement class invariant, canonical glue rep) for frames of lattices already scanned.
Key = sha1(inv + ':' + rep) truncated to 16 hex. Plain append-only text file; loaded into a set."""
import hashlib, os
import numpy as np


def key(tag, rep):
    """tag: complement invariant (drive13) or 'k:invariant' (drive.py)"""
    return hashlib.sha1((tag + ':' + ','.join(map(str, rep))).encode()).hexdigest()[:16]


class Records:
    def __init__(self, path):
        self.path = path; self.s = set()
        if os.path.exists(path):
            self.s = {l.strip() for l in open(path) if l.strip()}
        self.f = open(path, 'a')

    def __contains__(self, k):
        return k in self.s

    def add(self, k):
        if k not in self.s:
            self.s.add(k); self.f.write(k + '\n'); self.f.flush()


class PartRecords:
    """Records split by complement class, for many workers: ROOT/<k>_<inv16>/<worker>.txt. A worker appends only to
    its own files, so syncing ROOT with a bucket (rsync both ways) never conflicts. Membership is checked only within
    the partition of the class being enumerated (reload() picks up files that other workers synced in)."""

    def __init__(self, root, worker):
        self.root = root; self.worker = worker; self.f = {}; self.s = {}

    def _dir(self, k, inv):
        return os.path.join(self.root, '%d_%s' % (k, inv[:16]))

    def reload(self, k, inv):
        """Incremental: read only what was appended to the partition's files since the last reload. Keys are kept
        as a sorted uint64 array plus a small set (a Python set of 16-char strings took ~70 bytes a key: the big
        k=13 class 2 has ~1e7 keys, times 32 workers on one VM)."""
        d = self._dir(k, inv); P = self.s.get((k, inv))
        if P is None:
            P = self.s[(k, inv)] = _Part()
        if os.path.isdir(d):
            for fn in os.listdir(d):
                p = os.path.join(d, fn); o = P.off.get(fn, 0)
                try:
                    if os.path.getsize(p) <= o:
                        continue
                    with open(p, 'rb') as fh:
                        fh.seek(o); b = fh.read()
                except OSError:
                    continue
                b = b[:b.rfind(b'\n') + 1]; P.off[fn] = o + len(b)
                P.add_many(x for x in b.split(b'\n') if len(x) == 16)
        P.compact(); return len(P)

    def has(self, k, inv, rep):
        if (k, inv) not in self.s:
            self.reload(k, inv)
        return key('%d:%s' % (k, inv), rep) in self.s[(k, inv)]

    def add(self, k, inv, rep):
        h = key('%d:%s' % (k, inv), rep); s = self.s.get((k, inv))
        if s is not None:
            if h in s:
                return False
            s.add(h)
        if (k, inv) not in self.f:
            os.makedirs(self._dir(k, inv), exist_ok=True)
            self.f[(k, inv)] = os.path.join(self._dir(k, inv), self.worker + '.txt')
        # open, append, close: a worker writes to thousands of partitions, and keeping them open hit the
        # 1024-file limit (Too many open files) in production on 12-26
        with open(self.f[(k, inv)], 'a') as fh:
            fh.write(h + '\n')
        return True


class _Part:
    """set of 16-hex keys: sorted uint64 array + a small set of recent ints; offsets of the files read so far"""

    def __init__(self):
        self.a = np.zeros(0, dtype=np.uint64); self.new = set(); self.off = {}

    def add_many(self, xs):
        self.new.update(int(x, 16) for x in xs)

    def add(self, h):
        self.new.add(int(h, 16))

    def compact(self):
        if len(self.new) > 200000:
            self.a = np.union1d(self.a, np.fromiter(self.new, dtype=np.uint64, count=len(self.new))); self.new = set()

    def __contains__(self, h):
        x = int(h, 16)
        if x in self.new:
            return True
        i = np.searchsorted(self.a, np.uint64(x))
        return bool(i < len(self.a) and self.a[i] == x)

    def __len__(self):
        return len(self.a) + len(self.new)
