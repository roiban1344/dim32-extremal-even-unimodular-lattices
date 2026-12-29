"""Checks of t1check (cleanup/README.md, section 2). Build t1check first (make.py).
  python3 check.py p2 FILE.jsonl[.gz] [N] [--full]   P2 rows (gram, top): t1walk.t1 must stop at a 66/78 class of the
                                                    row's top; --full also compares the T1FULL output with fp2all byte for byte
  python3 check.py s FILE.jsonl HIST.jsonl.gz       S lattices the descent does not build (no 12/13-line frame, or only unsaturated ones) (label, gram as the upper
                                                    triangle): every one must give t1=0, hist0 equal to P1 (s-fp)"""
import gzip, json, os, re, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import t1walk   # noqa: E402

FP2ALL = os.path.join(HERE, '..', 'descent-driver', 'fp2all')
op = lambda f: gzip.open(f, 'rt') if f.endswith('.gz') else open(f)


def run(exe, s, **env):
    return subprocess.run([exe, '1'], input=s, capture_output=True, text=True, env=dict(os.environ, **env))


def p2(path, n, full):
    ok = tot = 0; ts = []; by = {}
    for i, line in enumerate(op(path)):
        if i >= n:
            break
        r = json.loads(line); s = t1walk.text(t1walk.from_upper(r['gram'])); t = time.time()
        d = t1walk.t1(t1walk.from_upper(r['gram'])); ts.append(time.time() - t); by[d['by']] = by.get(d['by'], 0) + 1
        good = d['t1'] == 1 and d['class'] in {c for c, m in r['top'] if m in (66, 78)}
        if full:
            strip = lambda x: re.sub(r'"t1":\d+,"done":\d+,|,"t_(enum|xor)":[0-9.]+', '', x)
            good &= strip(run(t1walk.T1CHECK, s, T1FULL='1').stdout) == strip(run(FP2ALL, s).stdout)
        ok += good; tot += 1
    print(json.dumps({'rows': tot, 'ok': ok, 'by': by, 'mean_sec': round(sum(ts) / len(ts), 4)}))
    return ok == tot


def s_check(path, hist):
    ref = {}
    for line in op(hist):
        r = json.loads(line); ref[r['label']] = r['hist0']
    bad = []; n = 0
    for line in op(path):
        r = json.loads(line); d = t1walk.t1(t1walk.from_upper(r['gram'])); n += 1
        if d['t1'] != 0 or d['hist0'] != ref[r['label']]:
            bad.append(r['label'])
    print(json.dumps({'rows': n, 'bad': bad}))
    return not bad


if __name__ == '__main__':
    a = sys.argv
    good = p2(a[2], int(a[3]) if len(a) > 3 and a[3].isdigit() else 10 ** 9, '--full' in a) if a[1] == 'p2' else s_check(a[2], a[3])
    sys.exit(0 if good else 1)
