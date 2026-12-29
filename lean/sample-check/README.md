# The Lean checker on 1,000 random rows

`Extremal32/Checker.lean` proves `check G = true → IsExtremal32 G` (`check_correct`). This is the result of running that checker
on 1,000 rows chosen uniformly at random from the list (28 December 2026).

| | |
|---|---|
| Population | all 11,044,268 rows (`lattices-00.jsonl.gz` to `lattices-13.jsonl.gz`, in the order of the labels) |
| Choice | `pick.py 1000 FILES`: the same reservoir sampling as `verify/kit.py --recompute 1000` (`random.Random(1)`, rows counted from 1) |
| Rows chosen | 981 with Aut L = {±1}, 19 others |
| Result | all 1,000 rows `ok` |
| Time | 2,978 s with 4 processes (about 12 core-seconds a row; about 7.4 s when run alone) |
| SHA-256 | input (labels and the 528 integers of the lower triangles) `cb8f991e…5b28`; output `results-1000.txt` `5ef54b67…d392` |

To repeat it, run in `lean/`, where `DATA` is the directory with the 14 files of the list:

```sh
lake exe cache get
lake build checker
python3 sample-check/pick.py 1000 DATA/lattices-*.jsonl.gz > sample.txt
.lake/build/bin/checker < sample.txt > results.txt
```

`pick.py` writes one line per row: the label and 528 integers. The checker writes the label and `ok` or `fail`. A row broken
on purpose (G[1,1] set to 2, which gives a vector of norm 2) gives `fail`.

All rows would take about 37,000 core-hours, so only a sample was checked.
