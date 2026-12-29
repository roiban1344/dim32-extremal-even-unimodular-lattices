# Code of the enumeration of the 32-dimensional extremal even unimodular lattices

A snapshot of the research code that produced the list of the 11,044,268 isometry classes of extremal even unimodular
lattices of dimension 32: the descent over frames, the full scan that gives each lattice its fingerprint, the clean-up
walk, and the final completeness check against the mass formula. The files are those of the development repository
(not public) as of 28 December 2026, the day after the computation, copied without their history. Apart from two docstring and default-path
edits, two comments in `budget10k/fast_frames.py` and the paths in `completeness/final-config.json`, the files are unchanged, so the code is the code that ran, with a few later additions (such as the stratified rescan `verify.py check --rescan --strata`). The additional check `fano-all/` is in the version of 29 December 2026. `MANIFEST.sha256` lists every file.

The programs are under the Apache License 2.0 (`LICENSE`), and the data and result files (such as `cloud/largest-groups.jsonl`, `tables/classes-k12.jsonl`, `tables/classes-k13.jsonl` and `fano-all/results.jsonl`) under CC BY 4.0; see `LICENSES.md`. Comments are left as they were: some are in Japanese, and some refer
to development notes and pull requests that are not public. [Internal references](#internal-references) explains them.

## Terms

- **Frame** (k-frame): all the vectors of norm 8 in one class of L/2L, if there are any. They are k pairs ±v_1, …, ±v_k, and
  v_1, …, v_k are pairwise orthogonal. The half sums and half differences (v_i ± v_j)/2 are vectors of norm 4 in L and
  generate a sublattice √2 D_k (k ≥ 2). For k ≥ 4 this sublattice has further vectors of norm 8, which lie in other
  classes of L/2L; for example (v_1 + v_2 + v_3 + v_4)/2. The full scan lists the classes of L/2L that hold at least 66 pairs
  {±x, ±y} of orthogonal norm-4 vectors with x + y in the class; a class with k(k−1)/2 such pairs is a k-frame.
- **Complement**: the orthogonal complement C of a k-frame, of rank 32 − k. L is glued from √2 D_k and C.
- **Fingerprint**: `fp` = the first 32 hexadecimal digits of SHA-256 of `hist0` (compact JSON), where `hist0` is the
  histogram computed by the full scan from the 146,880 norm-4 vectors of L, one from each of the 73,440 pairs ±x (`descent-speedup/fptop.c`). It is an
  isometry invariant: lattices with different fingerprints are not isometric.
- **S**: the 143,329 lattices with Aut L ≠ {±1}, classified earlier; every other lattice has Aut L = {±1}.

## Layout

| Directory | Content |
|---|---|
| `descent-driver/` | The descent. `tables13.py`, `tables12.py`: tables of one complement class (k = 13 and k = 12). `glueorb.c`, `orb12.c`: the glue orbits of a class. `drive.py`: for each orbit representative, build L, run the full scan, check that L is extremal and record all of its 12- and 13-frames; `dworker.py`: one worker on a task list. `records.py`: the record of scanned frames (canonical forms), so that each lattice is scanned about once. `closure.py`: tables for complement classes that the scans found (self-closure). `plan.py`: task lists. `recheck.py`, `recover_vm.py`: the search for and recovery of lattices lost by interrupted runs. `k13-classes.json`, `k12-comps.jsonl`: the starting complement classes |
| `budget10k/`, `frame32/`, `half32/` | C implementations of the frame operations and of the isometry of complements. `budget10k/worker.py` is the entry point used in production (`worker.py dworker.py ...` or `worker.py drive.py ...`); it checks itself against `descent-driver/frames.py` every 50 frames |
| `descent-speedup/fptop.c` | The reference full scan (`hist0`, the classes with ≥ 66 pairs, the norm-4 vectors) |
| `enum-trivial/`, `q060/`, `walsh8/`, `paircut/`, `oddside/`, `splitframe/`, `glueshell/`, `pairhist/`, `twins/` | Faster full scans with the same output. `make.py` in each directory writes a C source from the one before it; each checks the SHA-256 of its input, so these files must not be edited. `descent-driver/build.sh` keeps a fast scanner only if it gives the same output as the reference on a test lattice, and `gscan.py` checks the first candidate of each class against the ordinary scan |
| `enum-trivial/nb.py`, `enum-trivial/worker.py` | The random walk by even 2-neighbours (samples of the mass-weighted distribution) |
| `cloud/sfp.py` | Fingerprints of the lattices of S. `cloud/largest-groups.jsonl` holds lattices of S used as start points and test lattices |
| `cleanup/`, `halfwalk/`, `prescan/coset.c` | The clean-up: a random walk that does the full scan only for lattices that the descent cannot build (no saturated 12- or 13-frame whose complement class has a table). `halfwalk/runner.py` is the production entry point; it runs `cleanup/t1walk.py` with a faster step |
| `completeness/` | The final check (`verify.py`) and the union of two runs (`merge.py`) |
| `checks/` | Programs of three sampled checks of the finished rows (runs `rescan-1`, `frames2s1-0`, `aut-cert-1`), written after the search. `checks/README.md` gives the commands and the exit codes |
| `tables/` | The Gram matrices of the 20 (k = 13) and 531 (k = 12) complement classes whose tables the descent used, with the SHA-256 of the production table files, and `rebuild.py`, which rebuilds the tables and compares them (below) |
| `examples/class2/` | A small example of the descent and the final check (below) |
| `fano-all/`, `fanosib/`, `eleven/`, `two32/` | The count of √2J in the complements of frames of size 11 (computation record, section 3.5; not used in the proof). `fano-all/f11.c` is the frame scanner of the verification kit (`verify/frames.c`, an earlier version) that also writes out up to 8 cosets with k(c) = 11, those with the smallest numbers; `fano-all/fanocheck.py` uses the modules `fanosib/bridge.py`, `fanosib/lagrange.py`, `eleven/direct.py` and `two32/neighbors.py` (below) |

Not included: the scripts that started cloud instances, distributed task lists, synchronised the records between
instances and watched cost; benchmarks and one-off experiments; the development notes.

## Rebuilding the class tables

The tables of the complement classes are not distributed: they take about 5 GB and are determined by the Gram
matrices. `tables/classes-k13.jsonl` and `tables/classes-k12.jsonl` hold one line per class: its name, its invariant,
|O(C)|, its Gram matrix, and the SHA-256 of each file of the production table. The k = 12 list has the 483 classes of
the tables at the start of the run and the 48 classes that the scans found and that were tabulated during the run
(self-closure); for those 48 only the invariant is listed.

```sh
python3 tables/rebuild.py OUT                          # all classes; or --k 13, --only NAME,..., --max-order N
TABLES13="$PWD/OUT/tables13/*" TABLES12="$PWD/OUT/tables12/*" python3 descent-driver/drive.py ...
```

`rebuild.py` builds each class with `descent-driver/tables13.py` or `tables12.py` and checks the invariant and, where
listed, every file byte for byte. Checked on 28 December 2026: k = 13 classes 2 (|O(C)| = 512, 32 s) and 15 (55,296,
36 s), k = 12 class c12 (20 s), all files equal to production; one of the 48 added classes (45 s), invariant equal.
Classes with large groups need much more time and memory: `tables12.py` switches to a Schreier-generator method above
4 GB of group elements, and the largest class (|O(C)| = 589,824) was built on a large-memory instance. The time for
all 551 classes has not been measured.

## Requirements

Linux on x86-64 with AVX-512 (BW and VPOPCNTDQ; the computation ran on Intel Xeon and AMD Zen 4), gcc, Python 3.11 or
later, NumPy, and cypari2 (PARI/GP 2.15 or later; on Debian `apt install python3-cypari2`). Tested with Python 3.13,
NumPy 2.5, cypari2 2.2.9 (PARI 2.19.1) and gcc 13.

```sh
sh descent-driver/build.sh                       # scanners, orbit enumerators, C libraries (about 20 s)
CLEANUP_BIN=$PWD/local/cleanup sh halfwalk/build.sh   # clean-up binaries (CLEANUP_BIN must be set)
```

## The final check

`completeness/verify.py` reads every output (descent rows, lattices given by their Gram matrix, the fingerprints of S)
and accepts the list as complete only if all of the following hold.

1. Each distinct fingerprint has a representative Gram matrix that is integral, symmetric, even, of determinant 1
   (exact) and positive definite with no nonzero vector of norm ≤ 2 (PARI `qfminim`). Descent rows are rebuilt from
   their glue data and the class tables. S is checked by the classification itself.
2. Rows with the same fingerprint have the same `hist0`, the same largest frame and the same numbers of 12- and
   13-frames. One spot check per complement class recomputes the fingerprint of a rebuilt lattice with the reference
   scan.
3. A lattice whose fingerprint is not that of a lattice of S is not isometric to one, so its group is {±1} and it
   weighs 1/2; a lattice of S weighs 1/|Aut L|.
4. The weights add up exactly (rational arithmetic) to the mass of the genus of rootless even unimodular lattices of
   dimension 32, 1310037331282023326658917/238863431761920000 (King 2003).

Isometric lattices have equal fingerprints, so the distinct fingerprints count isometry classes from below; if two
non-isometric lattices shared a fingerprint, the sum of the weights would fall short of the mass. Equality therefore
leaves no class out and counts none twice. The check assumes three things: that the full scan computes `hist0`
correctly (if two isometric lattices got different fingerprints and at the same time a class were missing, the two
errors could cancel in the sum), the classification of S, and King's mass.

```sh
python3 completeness/verify.py index CONFIG OUT
python3 completeness/verify.py reps OUT
JOBS=4 python3 completeness/verify.py check CONFIG OUT I N     # shard I of N
python3 completeness/verify.py spot CONFIG OUT
python3 completeness/verify.py final CONFIG OUT
```

The format of CONFIG is in the docstring of `verify.py`; `completeness/final-config.json` is the configuration of the
final run. The run had absolute paths on its instance; here they are relative, and nothing else is changed: `out-all`
holds the outputs of the descent, `tables13` and `tables12` the class tables, `final-in` the Gram files and S, and
`descent-driver` is the directory of this snapshot. Put your files there, or change the paths.

## Example

`examples/class2/run.sh` runs the whole chain on a small piece: the table of the k = 13 complement class 2, slice 30
of 84 of its glue orbits (76 orbits), the descent driver on them, and the final check on the result together with the
three lattices of S that occur among them. It takes about 3 minutes on one core and checks the outputs against
`examples/class2/expected/`: the fingerprint and verdict of each of the 76 rows, and the final check (76 distinct
lattices, 3 of them in S, mass 73/2 + 3/4 = 149/4, no problem found). The verdict is `"complete": false` because the
example holds only 76 of the 11,044,268 classes; the full check needs the full outputs of the search (about 47 GB), which are not published: they are produced again by
running the phases. The published list is checked by the verification kit (`verify/kit.py` of record A).

```sh
sh examples/class2/run.sh        # WORK=dir to choose where it writes (default examples/class2/work)
```

## Frames of size 11

The computation record, section 3.5, and the paper's appendix on lattices of particular interest cite this count:
for 154 frames of size 11 (two from each of the 71 NTALs with k_max = 11 and from 6 TALs drawn at random), the
complement H (rank 21, determinant 2¹¹) of the frame, its 75,735 lattices T with 2H ⊂ T ⊂ H and T/√2 integral
unimodular, and the lines of norm 4 in each T. It is not used in the proof of the main theorems.

```sh
gcc -O3 -march=native -fopenmp -o fano-all/f11 fano-all/f11.c -lm
python3 fano-all/fanocheck.py ROWS.jsonl 2 > results.jsonl     # 2 = frames per lattice
```

ROWS.jsonl holds rows of the published data (`label`, `aut_order`, `k_max`, `a`, `gram_lower`); `fanocheck.py` runs
`fano-all/f11` from its own folder and imports the three other folders by their place next to `fano-all/`, so keep
the layout. For each lattice and frame, `res` is [number of the coset, number of T with root system A₃⁷, fewest lines in
a T, number of T with 42 lines]. `fano-all/results.jsonl` is the output of the run of 29 December 2026 on the 77 lattices
(about 40 minutes on 4 cores). It needs SciPy in addition to the requirements above.

## Internal references

The comments are kept as they ran. Nine files have comments in Japanese (`budget10k/fast_frames.py`,
`budget10k/frames_fast.c`, `cleanup/make_probe.py`, `cleanup/witness.h`, `completeness/merge.py`,
`descent-driver/frames.py`, `paircut/make.py`, `q060/fp2color.c`, `walsh8/make.py`); the code itself does not depend
on them. A date such as `12-27` is a day in December 2026. `README`, `REPORT.md` and `README section N` are
development notes that are not included; what they explain about the method is summarised in this README.

Pull requests of the development repository, written `#N` or `PR #N`:

| Reference | What it added | Where |
|---|---|---|
| #44 | A faster full scan with the same output as `fp32v2` | `enum-trivial/fp32v3.c` |
| #46 | A pair scanner that splits the classes by two colours (`fp2all`); the base of the Walsh scanners | `q060/fp2color.c` |
| #49, #52 | The frame operations in C, and a fix to match #50 | `budget10k/` |
| #50 | Lower memory per class; slicing the orbit enumeration by its first two elements (`full2`) | `descent-driver/` |
| #64 | PARI matrices built column by column, so that the PARI heap does not grow (older cypari2 leaked matrix entries) | `descent-driver/pmat.py` |
| #68 | The integer kernel and right inverse of a 12- or 13-frame | `frame32/` |
| #69 | Shorter processing of frames whose class has a table | `half32/` |
| #77 | A full scan by a Walsh transform, without forming pairs (`fpwalsh`) | `paircut/` |
| #78 | The first half of that transform in 8 bits (`fpwalsh8`) | `walsh8/` |
| #88 | The last 8 points of the 16-bit transform folded into the count | built on by `oddside/plain.py` |
| #102 | The minimal shell of a glued lattice from the table of its complement | `glueshell/`, `descent-driver/gscan.py` |
| #103 | The Walsh sums split by the sign changes of the frame | `splitframe/` |
| #106 | The outer half recovered from the norm-6 cosets | `oddside/` |
| #112 | The low frequencies recovered from four overlapping sums | `pairhist/` |
| #188 | The clean-up's first test: a witness for the first class of 66 or 78 pairs | `cleanup/make_probe.py`, `cleanup/witness.h` |
| #389 | The final run in resumable shards; one PARI thread per process | `completeness/verify.py` |
| #413 | The stratified rescan of fingerprints with the reference scan (`check --rescan --strata`) | `completeness/verify.py` |

Other labels:

| Reference | Meaning |
|---|---|
| Q004 | The clean-up walk (`cleanup/`, `halfwalk/`) |
| Q060 | The work on faster full scans (`q060/`, `walsh8/`, `paircut/`, `oddside/`, `splitframe/`, `pairhist/`) |
| J5 | The decision to rescan a stratified sample of fingerprints with the reference scan |
| RULES 5.6 (c) | The rule that a clean-up lattice counts as found only after its automorphism group is computed (`cleanup/aut.py`) |
