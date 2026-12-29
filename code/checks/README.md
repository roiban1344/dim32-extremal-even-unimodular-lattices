# Programs of the sampled checks

The programs of three runs on finished rows of the list (paper, Section 8.5; results in the computation record, 3.3).
They were not used in the search. `ROWS` is the 14 files `lattices-*.jsonl.gz` of the data.

| Run | Check | Commands |
|---|---|---|
| `rescan-1` | (K4), first sample: 100,000 rows, production scanner | `python3 rescan_pick.py 100000 rescan-1 sample.jsonl.gz ROWS`, then `FP32=<scanner> python3 rescan.py out.jsonl sample.jsonl.gz` (scanner: `../descent-driver/build.sh`) |
| `frames2s1-0` | (K4), second sample: 29,665 rows, independent program | `cc -O3 -march=native -o framepairs framepairs.c -lm`, `python3 -I shard.py 512 shards ROWS`, then `python3 -I frames2_check.py -j JOBS --take 29665 out.jsonl shards/shard-0000.jsonl.gz shards/shard-0001.jsonl.gz` |
| `aut-cert-1` | (K11): 300 rows with Aut L = {±1} | `cc -O3 -march=native -fopenmp -o certify certify.c -lm`, then `python3 autcert_sample.py 300 aut-cert-1 ./certify THREADS out.jsonl ROWS` |

The run `frames2s1-0` was to check shards 0 and 1; it reached its time limit after all 21,416 rows of shard 0 and 8,249 rows of
shard 1. The second word of `rescan_pick.py` and `autcert_sample.py` is the prefix of the hash that selects the rows; it was fixed before the
rows were written.

Exit codes: `rescan.py` and `frames2_check.py` give 0 if every row of the sample agrees, 1 if a row differs or could not be
computed, and 2 if rows are left when the time limit is reached. They can be started again with the same output file: only
rows that agreed are skipped. `autcert_sample.py` gives 0 only if the requested number of rows was found and all are certified.
