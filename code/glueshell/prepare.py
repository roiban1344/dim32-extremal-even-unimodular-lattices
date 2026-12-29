"""Build a reusable mmap file of the needed dual shell, indexed by A_C."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter

import numpy as np
import build
import disc


def load(tab):
    gc = np.load(tab/'GC.npy', allow_pickle=True).astype(np.int64)
    dc = disc.Disc(gc.tolist())
    k = 32-len(gc)
    if k not in (12, 13) or dc.d != ({12: [4, 4]+[2]*10, 13: [8]+[2]*12}[k]):
        raise ValueError('unexpected Smith factors')
    mins = np.fromfile(tab/'mC.bin', '<i2').astype(int)
    if len(mins) != dc.N or mins[0] or np.min(mins[1:]) <= 0:
        raise ValueError('bad mC')
    mins = np.minimum(mins*(8//dc.den), 32)
    return gc, dc, mins


def tag(gc, dc, mins):
    h = hashlib.sha256()
    for a in (gc, dc.U[dc.idx] % 8, mins):
        h.update(np.ascontiguousarray(a, dtype='<i8').tobytes())
    return h.digest()


def bareiss(h):
    a = np.array(h, dtype=object)
    prev = 1
    for i in range(len(a)):
        d = a[i, i]
        if d <= 0:
            raise ValueError('nonpositive pivot')
        r = a[i, i+1:]
        block = d*a[i+1:, i+1:]-np.outer(r, r)
        if np.any(block % prev):
            raise ValueError('nonexact elimination')
        a[i+1:, i+1:] = block//prev
        prev = d
    return np.triu(a)


def main(tab, exe, dest):
    start = perf_counter()
    gc, dc, mins = load(tab)
    q = 8*build.M(gc)**-1
    if build.pari.denominator(q) != 1:
        raise ValueError('nonintegral scaled dual')
    u = build.pari.qflllgram(q)
    a = bareiss((u.mattranspose()*q*u).python())
    change = np.array(u.python(), dtype=object)
    s = dc.U[dc.idx] @ change
    params = [32-len(gc), *a.flat, *change.flat]
    for row, d in zip(s, dc.d, strict=True):
        params.extend([d, *(row % d)])
    params.extend(mins)
    p = subprocess.run([exe.resolve()], input=' '.join(map(str, params)).encode(),
                       stdout=subprocess.PIPE, check=True)
    rows = np.frombuffer(p.stdout, dtype=[('id','<u2'), ('vector','i1',20)])
    idx = rows['id']
    order = np.argsort(idx, kind='stable')
    offsets = np.cumsum(np.r_[0, np.bincount(idx, minlength=dc.N)])
    if offsets[-1] >= 2**32 or len(offsets) != dc.N+1:
        raise ValueError('table size')
    with dest.open('xb') as out:
        out.write(tag(gc, dc, mins))
        mins.astype('u1').tofile(out)
        offsets.astype('<u4').tofile(out)
        rows['vector'][order].tofile(out)
    print(json.dumps(dict(k=32-len(gc), vectors=len(rows), pure=int(offsets[1]),
                          size=dest.stat().st_size, seconds=perf_counter()-start)))


if __name__ == '__main__':
    main(*map(Path, sys.argv[1:]))
