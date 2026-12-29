#!/bin/sh
# build the two binaries the driver uses (AVX-512 machine; fptop has a portable parity fallback)
set -e; cd "$(dirname "$0")"
gcc -O3 -march=native -fopenmp -DTOPM=66 -o fptop66 ../descent-speedup/fptop.c -lm
gcc -O3 -march=native -o glueorb glueorb.c -lm
gcc -O3 -march=native -o fp32v2 ../enum-trivial/fp32v2.c -lm
# fp32v3 (PR #44): same output and MINOUT byte for byte, ~20% faster; frames.py prefers it when built
[ -f ../enum-trivial/fp32v3.c ] && gcc -O3 -march=native -o fp32v3 ../enum-trivial/fp32v3.c -lm || true
# fp2color -DALL_PAIRS (PR #46): same output and MINOUT as fp32v2, ~15% faster than fp32v3; frames.py prefers it
[ -f ../q060/fp2color.c ] && gcc -O3 -march=native -DALL_PAIRS -o fp2all ../q060/fp2color.c -lm || true
# Walsh full scans: no pair generation, same output and MINOUT as fp2all; frames.py prefers fpwalsh8 (PR #78), then fpwalsh (PR #77).
# Each is built only where it compiles (AVX-512 BW + VPOPCNTDQ) and kept only if it matches fp2all byte for byte on a test lattice here.
cat > walshcheck.py <<'PY'
import json, os, re, subprocess, sys, tempfile
g = json.loads(open('../cloud/largest-groups.jsonl').readline())['gram']
s = ''.join(' '.join(map(str, r)) + '\n' for r in g).encode()
out = []
for exe in ('./fp2all', sys.argv[1]):
    with tempfile.NamedTemporaryFile() as t:
        p = subprocess.run([exe, '1'], input=s, capture_output=True, env=dict(os.environ, TOPMIN='66', MINOUT=t.name))
        out.append((p.returncode, re.sub(rb',"t_(?:enum|xor)":[0-9.]+', b'', p.stdout), open(t.name, 'rb').read()))
sys.exit(0 if out[0] == out[1] and out[0][0] == 0 and len(out[0][2]) == 73440 * 32 else 1)
PY
for w in paircut:fpwalsh:"walsh" walsh8:fpwalsh8:""; do
  d=${w%%:*}; r=${w#*:}; exe=${r%%:*}; arg=${r#*:}; rm -f $exe
  if [ -f ../$d/make.py ] && [ -x fp2all ] && python3 ../$d/make.py $arg > $exe.c && gcc -O3 -march=native -I../$d -o $exe $exe.c -lm 2>/dev/null; then
    python3 walshcheck.py ./$exe || rm -f $exe
  fi
done
# C frame operations for budget10k/worker.py (PR #49/#52): frame + invariant 1.4 -> 0.47 s per lattice
[ -f ../budget10k/frames_fast.c ] && gcc -O3 -march=native -shared -fPIC -o ../budget10k/frames_fast.so ../budget10k/frames_fast.c -lm || true
# registered-frame kernels for drive.py (PR #68 frame32, PR #69 half32)
gcc -O3 -march=native -fPIC -shared -o ../frame32/libframe32.so ../frame32/split.c
gcc -std=c11 -O3 -march=native -shared -fPIC -o ../half32/libhalf32.so ../half32/solve.c
gcc -O3 -march=native -o orb12 orb12.c -lm
gcc -O3 -march=native -o leafb leafb.c -lm
# glue-candidate scans from the complement table (PR #102 glueshell + PR #103 splitframe): same output and MINOUT as
# fpwalsh8; gscan.py checks the first candidate of each class against frames.scan and falls back on any failure.
rm -f fpjoint shelldual
# fpjoint = PR #106 oddside on top (outer half from the norm-6 classes), else plain #102+#103
if [ -x fpwalsh8 ] && { { python3 ../oddside/make.py ../splitframe ../glueshell > fpjoint.c && gcc -O3 -march=native -I../oddside -I../splitframe -I../glueshell -I../walsh8 -o fpjoint fpjoint.c -lm 2>/dev/null; } || { python3 ../splitframe/make.py ../glueshell > fpjoint.c && gcc -O3 -march=native -I../splitframe -I../glueshell -I../walsh8 -o fpjoint fpjoint.c -lm 2>/dev/null; }; }; then
  gcc -O3 -march=native -o shelldual ../glueshell/dual.c 2>/dev/null || rm -f fpjoint
fi
# PR #112 H1 on top of fpjoint (low frequencies from four overlapping sums and F1..F3; same output and MINOUT).
# pairhist/make.py pins the #106 source by its file name, so it reads jointodd.c in a scratch folder.
if [ -x fpjoint ] && grep -q residual.h fpjoint.c && [ -f ../pairhist/make.py ]; then
  h=$(mktemp -d); cp fpjoint.c $h/jointodd.c
  if python3 ../pairhist/make.py ../oddside $h/jointodd.c > $h/fpjoint4.c && gcc -O3 -march=native -I../pairhist -I../oddside -I../splitframe -I../glueshell -I../walsh8 -o $h/fpjoint4 $h/fpjoint4.c -lm 2>/dev/null; then
    mv $h/fpjoint4 fpjoint; cp $h/fpjoint4.c fpjoint.c
  fi
  rm -rf $h
fi
