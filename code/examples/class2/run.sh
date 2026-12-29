#!/bin/sh
# Small end-to-end example: one slice of the k=13 descent for complement class 2, then the final check on its output.
# About 3 minutes on one x86-64 core with AVX-512. Writes only into WORK (default ./work). See README.md here.
set -eu
EX=$(cd "$(dirname "$0")" && pwd); ROOT=$(cd "$EX/../.." && pwd); D=$ROOT/descent-driver
WORK=${WORK:-$EX/work}; mkdir -p "$WORK"; cd "$WORK"
[ -x "$D/glueorb" ] || sh "$D/build.sh"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PARI_STACK=5e8
# 1. the table of class 2 (|O(C)| = 512) from its Gram in k13-classes.json
python3 -c "import json,sys; json.dump(json.load(open(sys.argv[1]))['reps'][2]['gram'], open('gram2.json','w'))" "$D/k13-classes.json"
[ -f tables13/2/info.json ] || python3 "$D/tables13.py" gram2.json tables13/2
# 2. slice 30 of 84 of its glue orbits (76 orbits)
(cd tables13/2 && [ -f reps_30.bin ] || "$D/glueorb" full 30 84 > ../../glueorb.log)
# 3. the descent driver on those orbits, through the production entry point (C frame operations)
mkdir -p out; rm -f out/k13_2_t0_r30_84.jsonl out/k13_2_t0_r30_84.jsonl.queue.jsonl; rm -rf records
TABLES13="$WORK/tables13/*" TABLES12="$WORK/none/*" RECORDS=$WORK/records WORKER=example \
  python3 "$ROOT/budget10k/worker.py" drive.py 13 tables13/2 0 out/k13_2_t0_r30_84.jsonl tables13/2/reps_30.bin > drive.json
# 4. the final check (completeness/verify.py) on this output and the three lattices of S among it
cat > config.json <<C
{"descent": [{"k": 13, "dirs": ["$WORK/out"], "tables": "$WORK/tables13"}], "gram": [],
 "S": {"fp": "$EX/s-fp.jsonl", "db": "$EX/s-aut.jsonl"},
 "mass": "1310037331282023326658917/238863431761920000", "N": 11044268, "driver": "$D"}
C
rm -rf v; V=$ROOT/completeness/verify.py
python3 "$V" index config.json v > index.json; python3 "$V" reps v > reps.json
JOBS=1 python3 "$V" check config.json v 0 1 > check.json; JOBS=1 python3 "$V" spot config.json v > spot.json
python3 "$V" final config.json v > final.json
python3 "$EX/compare.py" "$WORK" "$EX/expected"
