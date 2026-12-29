#!/bin/sh
# Build the cleanup binaries in local/cleanup (repository root): probe (#188 witness, first), t1check (exact count
# per prefix, second), and the descent's fptop66 is the uint16 fallback (descent-driver/build.sh).
set -eu
cd "$(dirname "$0")/.."
d=${CLEANUP_BIN:-../../local/cleanup}
mkdir -p "$d"
python3 oddside/plain.py > "$d/plain.c"
python3 cleanup/make_probe.py "$d/plain.c" > "$d/probe.c"
gcc -O3 -march=native -Iwalsh8 -Ioddside -Ipairhist -Icleanup "$d/probe.c" -o "$d/probe" -lm
python3 cleanup/make.py > "$d/t1check.c"
gcc -O3 -march=native -Iwalsh8 "$d/t1check.c" -o "$d/t1check" -lm
[ -x descent-driver/fptop66 ] || gcc -O3 -march=native -fopenmp -DTOPM=66 -o descent-driver/fptop66 descent-speedup/fptop.c -lm
gcc -O3 -march=native -shared -fPIC prescan/coset.c -lm -o "$d/coset.so"
gcc -O3 -march=native -shared -fPIC cleanup/compinv.c -o "$d/compinv.so"
