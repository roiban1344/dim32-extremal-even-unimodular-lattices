"""Join two verify.py runs by fingerprint: the AWS run (job final, cloud/aws/final.sh) and a local run on the rows that
only the GCP VMs wrote (GCS out/, the 4 deleted VMs included). Each run already removed duplicates, checked
extremality (check) and the table versions (spot) by itself; this takes the union of their distinct fingerprints and
weighs it against King's mass again, as verify.py final does for one run (README, 判定の論理).

  merge.py AWS_DIR AWS_FPS LOCAL_DIR CONFIG

AWS_DIR    what final.sh uploaded to s3 audit/final/<name>/: final.json, reps.json, index.json, check/*.json
           (with index.npz and reps.npz, if they were uploaded, the AWS fingerprints are read from there)
AWS_FPS    otherwise: a text file, one fp a line, of every fingerprint the AWS run indexed (descent outputs under
           prod/out/, the Gram files, S). Accepted only if its size equals the run's distinct count (reps.json):
           together with AWS_FPS containing every fp of the AWS index, that makes the two sets equal
LOCAL_DIR  a verify.py run (index, reps, check 0 1, spot) on the GCP-only rows, with S in its CONFIG
CONFIG     the local run's CONFIG (S, mass, N)

Prints JSON: complete when both runs are clean, every new fp of the local run was checked there, the joined weight
equals King's mass exactly and the joined count equals N. Cross-check: 2 x (the AWS run's mass deficit) must equal
the number of local fingerprints outside the AWS set and outside S."""
import glob, json, os, sys
from fractions import Fraction
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify  # noqa: E402


def fps_of(d, which):
    """fingerprints (as Python ints) of the representatives (which='reps') of a verify.py output dir"""
    z = verify.load(d, 'index.npz'); R = verify.load(d, 'reps.npz')['rep']
    hi, lo = z['hi'][R].astype(object), z['lo'][R].astype(object)
    return {(int(h) << 64) | int(l) for h, l in zip(hi, lo)}, z, R


def clean_run(d, problems, tag):
    """check shards and spot of one run: present and without failures"""
    sh = [json.load(open(p)) for p in glob.glob(os.path.join(d, 'check', '*_*.json'))
          if not os.path.basename(p).startswith('strata')]   # check --rescan --strata samples (#413) are not shards
    if not sh:
        problems.append([tag, 'no check shard'])
    n = {s['nshard'] for s in sh}
    if len(n) != 1 or len(sh) != next(iter(n), 0):
        problems.append([tag, 'check shards incomplete', sorted((s['shard'], s['nshard']) for s in sh)])
    for s in sh:
        if s['failed'] or s['checked'] != s['expected']:
            problems.append([tag, 'check failed', s['shard'], s['failed'], s['checked'], s['expected']])
    sp = os.path.join(d, 'check', 'spot.json')
    if not os.path.exists(sp):
        problems.append([tag, 'spot missing'])
    elif json.load(open(sp))['failed']:
        problems.append([tag, 'spot failed', json.load(open(sp))['fails'][:20]])
    return sum(s['checked'] for s in sh)


def main(aws_dir, aws_fps, local_dir, cfg):
    problems = []
    fa = json.load(open(os.path.join(aws_dir, 'final.json')))
    ra = json.load(open(os.path.join(aws_dir, 'reps.json')))
    other = [p for p in fa['problems'] if 'mass' not in p[0]]     # the only problem allowed: the GCP-only deficit
    if other:
        problems.append(['aws final', other])
    if Fraction(fa['mass']) > Fraction(fa['mass_king']):         # two isometric lattices with different fps
        problems.append(['aws mass exceeds King', fa['mass']])
    if any(ra['same_fp_other_invariants'].values()):
        problems.append(['aws same fp, other invariants', ra['same_fp_other_invariants']])
    clean_run(aws_dir, problems, 'aws')

    # the AWS set of fingerprints
    if os.path.exists(os.path.join(aws_dir, 'index.npz')):
        A, _, _ = fps_of(aws_dir, 'reps'); a_src = 'index.npz'
    else:
        A = {int(l.strip(), 16) for l in open(aws_fps) if l.strip()}; a_src = os.path.basename(aws_fps)
    if len(A) != ra['distinct']:
        problems.append(['aws fps: size != reps.json distinct', len(A), ra['distinct']])

    # the local run
    ri = json.load(open(os.path.join(local_dir, 'index.json')))
    rl = json.load(open(os.path.join(local_dir, 'reps.json')))
    if ri['fail']:
        problems.append(['local index', ri['fail']])
    if any(rl['same_fp_other_invariants'].values()):
        problems.append(['local same fp, other invariants', rl['same_fp_other_invariants']])
    checked = clean_run(local_dir, problems, 'local')
    L, z, R = fps_of(local_dir, 'reps')
    src = z['src'][R]
    reps_fp = [(int(h) << 64) | int(l) for h, l in zip(z['hi'][R].astype(object), z['lo'][R].astype(object))]
    Sfp = {f for f, s in zip(reps_fp, src) if s == verify.SRC_S}
    new = {f for f, s in zip(reps_fp, src) if s != verify.SRC_S and f not in A}   # checked by the local run
    if not Sfp <= A:
        problems.append(['S fps not in the AWS set', len(Sfp - A)])
    if checked != int((src != verify.SRC_S).sum()):
        problems.append(['local check count != non-S representatives', checked, int((src != verify.SRC_S).sum())])

    m = Fraction(cfg['mass']); N = int(cfg['N'])
    mass = Fraction(fa['mass']) + Fraction(len(new), 2)
    distinct = ra['distinct'] + len(new)
    deficit2 = 2 * (m - Fraction(fa['mass']))
    if deficit2 != len(new):
        problems.append(['2 x aws deficit != new local fps', str(deficit2), len(new)])
    res = dict(aws=dict(distinct=ra['distinct'], mass=fa['mass'], deficit_x2=str(deficit2), fps_from=a_src),
               local=dict(distinct=rl['distinct'], non_S=int((src != verify.SRC_S).sum()), checked=checked,
                          in_aws=len(L & A), new=len(new)),
               distinct=distinct, N=N, distinct_eq_N=distinct == N, mass=str(mass), mass_king=str(m),
               mass_eq=mass == m, problems=problems)
    res['complete'] = not problems and mass == m and distinct == N
    return res


if __name__ == '__main__':
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    print(json.dumps(main(sys.argv[1], sys.argv[2], sys.argv[3], json.load(open(sys.argv[4]))), indent=1))
