"""Full scan of a glue candidate from its complement table (lab PR #102 glueshell + PR #103 splitframe).

The ordinary path builds L, then the scanner enumerates the 73,440 minimal lines of L from its Gram matrix.
Here the minimal shell is assembled from the dual shell of the complement C (precomputed once per class,
about 2 s and 11-19 MB, file shell.bin in the class directory), and the Walsh sums on the frame's orthogonal
space are split along the frame (PR #103). The scanner prints the same JSON (except nodes/t_enum/t_xor) and
writes the same MINOUT bytes as fpwalsh8 on the same Gram matrix.

Safety: the packet's Gram must equal build.build's G; the first candidate of each class in each process is
also scanned the old way and must agree byte for byte; any failure falls back to frames.scan for that row
(and a failed self-check disables this path for the class). Enabled when the binaries fpjoint and shelldual
were built by build.sh and GLUESCAN is not 0."""
import json, os, re, subprocess, sys, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R32 = os.path.dirname(HERE)
for _d in ('glueshell', 'splitframe', 'twins'):
    if os.path.join(R32, _d) not in sys.path:
        sys.path.insert(1, os.path.join(R32, _d))
import build, frames

JOINT = os.path.join(HERE, 'fpjoint')
DUAL = os.path.join(HERE, 'shelldual')
_fam = {}
_ok = {}       # (k, cdir, t) -> True after the self-check, False if disabled
stats = dict(glue=0, fallback=0, checked=0, disabled=0)


def enabled():
    return os.environ.get('GLUESCAN', '1') != '0' and os.path.exists(JOINT) and os.path.exists(DUAL)


def shell_table(cdir):
    """shell.bin of the class directory, made once (atomic rename; concurrent workers may both make it)."""
    dest = os.path.join(cdir, 'shell.bin')
    if not os.path.exists(dest):
        import prepare
        from pathlib import Path
        fd, tmp = tempfile.mkstemp(dir=cdir, prefix='.shell.'); os.close(fd); os.unlink(tmp)
        with open(os.devnull, 'w') as null:
            old = sys.stdout; sys.stdout = null
            try:
                prepare.main(Path(cdir), Path(DUAL), Path(tmp))
            finally:
                sys.stdout = old
        os.replace(tmp, dest)
    return dest


def family(cdir, t):
    if (cdir, t) not in _fam:
        import glue
        from pathlib import Path
        _fam[(cdir, t)] = glue.Family(Path(cdir), t)
    return _fam[(cdir, t)]


def _input(f, row):
    from input import basis
    g, packet = f.packet(row)
    mt = np.array(packet.split()[-(32 * 32):], dtype=np.int64).reshape(32, 32)   # 8 P G^-1, last 1024 numbers
    twice = build.Dk_basis(f.k) @ mt[:f.k]
    if np.any(twice % 2):
        raise ValueError('nonintegral frame')
    b = basis(g, twice // 2)
    return g, packet + (' '.join(map(str, b.flat)) + '\n').encode()


def _run(data, table):
    with tempfile.NamedTemporaryFile(suffix='.bin') as tf:
        env = dict(os.environ, MINOUT=tf.name, TOPMIN='66')
        env.pop('FPV', None); env.pop('SHELL_CHECK_ONLY', None)
        p = subprocess.run([JOINT, '--glue', table], input=data, capture_output=True, env=env)
        if p.returncode:
            return None
        raw = open(tf.name, 'rb').read()
    return p.stdout.decode(), raw


def scan(k, cdir, t, row, G):
    """(d, V) as frames.scan(G) gives them, for the candidate row of class cdir."""
    key = (k, cdir, t)
    if _ok.get(key) is False:
        stats['fallback'] += 1; return frames.scan(G)
    try:
        f = family(cdir, t if k == 12 else 0)
        g, data = _input(f, row)
        if not np.array_equal(g, np.asarray(G, dtype=np.int64)):
            raise ValueError('Gram differs from build.build')
        res = _run(data, shell_table(cdir))
        if res is None:
            raise ValueError('scanner failed')
        out, raw = res
        d = json.loads(out)
        if len(raw) != 73440 * 32 or not d.get('extremal'):
            raise ValueError('shell')
    except Exception as e:
        stats['fallback'] += 1
        if os.environ.get('GLUESCAN_DEBUG'):
            print('gscan fallback', key, repr(e), file=sys.stderr)
        return frames.scan(G)
    if key not in _ok:
        d0, V0 = frames.scan(G)
        drop = lambda x: {a: b for a, b in x.items() if a not in ('nodes', 't_enum', 't_xor')}
        same = (drop(d0) == drop(d)
                and np.array_equal(V0, np.frombuffer(raw, dtype=np.int8).reshape(-1, 32).astype(np.int64)))
        _ok[key] = bool(same); stats['checked'] += 1
        if not same:
            stats['disabled'] += 1
            print('gscan disabled for %s: self-check mismatch' % (key,), file=sys.stderr)
            return d0, V0
    stats['glue'] += 1
    return d, np.frombuffer(raw, dtype=np.int8).reshape(-1, 32).astype(np.int64)
