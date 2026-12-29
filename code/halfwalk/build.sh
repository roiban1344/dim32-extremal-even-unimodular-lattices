#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
d=${CLEANUP_BIN:-../../local/cleanup}
sh cleanup/build.sh
python3 halfwalk/make.py "$d/probe.c" > "$d/carry.c"
gcc -O3 -march=native -Ihalfwalk -Iwalsh8 -Ioddside -Ipairhist -Icleanup "$d/carry.c" -o "$d/carry" -lm
