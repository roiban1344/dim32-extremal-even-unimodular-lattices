# Computation record: the classification of the extremal even unimodular lattices of dimension 32

Zenodo record B, version 1: [doi:10.5281/zenodo.25716515](https://doi.org/10.5281/zenodo.25716515). Record A, the list of the 11,044,268 lattices and the verification kit, is
[doi:10.5281/zenodo.25716020](https://doi.org/10.5281/zenodo.25716020); the paper states the theorem and its proof. The
public repository is https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices. This record describes how the list was computed, at what scale, what was
checked, and how AI tools were used. It does not tell the history of the project.

## Contents

1. [What this record is for](#1-what-this-record-is-for)
2. [Specification of the computation](#2-specification-of-the-computation) (level 1)
3. [Scale, checks and limits](#3-scale-checks-and-limits) (level 2)
4. [Use of AI](#4-use-of-ai) (level 3)

---

## 1. What this record is for

The correctness of the list does not depend on how it was found. The paper proves completeness from four facts about
the list X (extremality of every entry, pairwise different fingerprints, the automorphism groups, and the mass
Σ 1/|Aut L| = m of King). The four facts are checked on the finished list as follows.

| Fact | What checks it | What it takes from elsewhere |
|---|---|---|
| (V1) extremality | the verification kit of record A, check 1, every row | — |
| (V2) different fingerprints | the kit, check 2: every fingerprint is the hash of the stored a, and all are different. That a is the frame distribution of G is recomputed for sampled rows (section 3.3); `--recompute all` does it for every row and was not run | for the rows not sampled, that the scanners of the search computed a correctly |
| (V3) groups | the kit, check 3: the stated generators are automorphisms, and for orders up to 10⁶ they generate a group of at least the stated order. A separate program, `paper/tools/s_rows_check.py`, compares the rows with \|Aut L\| > 2 with the classified lattices | Theorem 1.2 of the paper, for the statement that no group is larger |
| (V4) mass | the kit, check 4, exact rational sum | the value m of King |

So the search described here only has to be *reproducible*, not *exhaustive*: if it had missed a lattice, the mass
would fall short and the final check would fail. This record is written so that a reader can

- rerun any part of the search and get the same rows,
- see which program produced each Gram matrix of the list (the `source` field of record A),
- estimate what a rerun costs, and
- see which checks were made beyond the four facts, and what is still assumed.

Terminology follows the paper. A **line** is a pair ±v of vectors of norm 8. For a coset c ∈ L/2L, k(c) is the number
of lines in c; these lines are pairwise orthogonal and form a **k-frame**. A pair ±x of vectors of norm 4 is always
called a line of norm 4. The **frame distribution** is
a_k = |{c : k(c) = k}| for k = 1, …, k_max; record A stores it as the list `a` = (a_1, …, a_{k_max}). The
**fingerprint** is the first 128 bits of the SHA-256 of the pairs [k(k−1)/2, a_k] for k ≥ 2 with a_k > 0, in the
fixed text format of record A (a_1 is left out of the hash, since it is determined by the others), and k_max is the largest k with a_k > 0. S is the set of the 143,329 lattices with
Aut L ≠ {±1} (the paper, Theorem 1.2, the classification of the lattices with nontrivial automorphisms).
The rows of record A carry a label and a number from 1 to 11,044,268 (paper, Section 8.2). Both are computed from
|Aut L| and the frame distribution after the computation described here, and play no part in it.

## 2. Specification of the computation

### 2.1 Overview

The lattices of S were known before (earlier database, `source = database-v2`). The other 10,900,939 lattices, all
with Aut L = {±1}, were found by three methods, and then checked together.

| Step | Method | Finds | `source` in record A |
|---|---|---|---|
| Phase 1 | frame–glue enumeration with k = 13 | lattices with a saturated 13-frame whose complement class is in the tables | `frame-13` |
| Phase 2 | frame–glue enumeration with k = 12 | lattices with a saturated 12-frame that is not contained in a 13-frame | `frame-12` |
| Random-walk census | 2-neighbour random walk | samples from the connected component of the starting lattice, each class with weight nb(L)/\|Aut L\| (2.7) | `walk` |
| Cleanup | the same random walk, keeping only lattices that phases 1 and 2 do not build | lattices without a frame that the enumeration builds | `cleanup` |
| Final check | rebuild, check, deduplicate by fingerprint, sum the mass | the list X and the verdict `complete` | — |

**The `source` field.** Many lattices were found by more than one method (all the lattices of the random-walk census
were also built by phases 1 and 2, and some lattices were built in both phases). Each row of record A stores one Gram
matrix, and `source` names the program that produced that Gram matrix, not the method that found the lattice first.
The Gram matrix is chosen in this order:

1. a lattice of S: the Gram matrix of the earlier database (`database-v2`);
2. otherwise, if the random-walk census or the cleanup sampled the lattice: the Gram matrix of that sample (`walk` or
   `cleanup`);
3. otherwise, if an output of phase 1 contains it: a built row of phase 1 (verdict `own`, `dup`, `other` or `higher`),
   rebuilt from its glue data (`frame-13`). The lattice found by the re-scan of skipped rows (3.2) is such a row;
4. otherwise: a built row of phase 2 (`frame-12`).

This is the order database-v2, walk, cleanup, frame-13, frame-12 of the data (record A, `data/README.md`, "Source").

So the counts by `source` (3.2) differ from the counts by the step of first appearance.

The method is called *frame–glue enumeration* (paper, macro `\methodname`). In the code it is called
the *descent* (`descent-driver/`), because k is lowered from 13 to 12.

Paths below are relative to the code snapshot `code/` of this record.

### 2.2 Frames, complements and glue

Let F be a 13- or 12-frame of L, with lines ±v_1, …, ±v_k. The vectors (v_i ± v_j)/2 lie in L and have norm 4; they
span a sublattice R ≅ √2 D_k. The frame is **saturated** if L ∩ (R ⊗ ℚ) = R. Then the orthogonal complement
C = L ∩ R^⊥ has rank 32 − k and determinant 2^(k+2), and L is the overlattice of R ⊕ C given by an anti-isometry
φ: A_R → A_C between the discriminant forms. The discriminant group of C is

- k = 13: rank C = 19, A_C ≅ ℤ/8 × 𝔽₂¹²;
- k = 12: rank C = 20, A_C ≅ (ℤ/4)² × 𝔽₂¹⁰.

The glue φ is determined by the images of ρ_1, …, ρ_k (the classes of ε_i/√2) and ρ_s (the class of
(ε_1 + … + ε_k)/(2√2)) in A_C (`descent-driver/build.py`). Two glues give isometric lattices with isometric frames
exactly when they lie in one orbit of Aut R × O(C), where Aut R acts through W(B_k).

A **complement class** is an isometry class of such C. Each class is recorded with a **complement invariant**, a hash
of the degrees and triangle counts of the graph of minimal vectors of C (`descent-driver/frames.py`, `Scan.inv`).

### 2.3 Class tables

For each complement class, a table (`tables13.py` for k = 13, `tables12.py` for k = 12) holds:

- the discriminant quadratic form q_C and, for each class of A_C, the minimal norm m_C of its coset;
- the **candidates**: the classes of A_C that can be the image of some ρ_i (1,720 or 1,760 for k = 13);
- O(C)/{±1} as permutations of the candidates (computed with PARI `qfauto`). For k = 12 only the stabiliser of a
  base class t_0 and one coset representative per t are kept (`gperm`, `hrep.npz`).

For k = 12, a 12-frame whose image class t has m_C(t) ≤ 8 extends to a 13-frame, so it is not maximal and is left to
phase 1. Only the t with m_C(t) > 8 (`info.json`, field `tmax`) are enumerated.

### 2.4 Glue orbits

`glueorb.c` (k = 13) and `orb12.c` (k = 12) enumerate one representative of each orbit of glues modulo W(B_k) and
O(C)/{±1}, by orderly generation: a partial glue is extended only if it is the lexicographically smallest image under
the group. Each output row is the list of candidate positions, the class of ρ_s, and the order of the stabiliser.
The work for one class is split by the first two elements of the glue (`full2`) into **chunks**, which are the units
of work handed to workers.

### 2.5 Building and scanning one lattice

For each orbit representative, `descent-driver/drive.py` does the following.

1. Build the 32 × 32 Gram matrix of L from (R, C, φ) and LLL-reduce it (`build.py`, PARI).
2. **Full scan**: for all 2³² cosets of L/2L compute k(c); check det 1, evenness and the absence of norm-2 vectors;
   record the frame distribution, the fingerprint, and all lines of the 12- and 13-frames.
   The scan uses the Walsh sum W(c) = Σ_x (−1)^B(c,x), where x runs over the 73,440 lines of norm 4 (paper, Lemma 4.1).
   This turns the count of lines into a Walsh transform of the minimal vectors and needs no enumeration of pairs.
   k(c) is read off in this order:
   - q(c) ≠ 0 (all norms in c are 2 mod 4): k(c) = 0;
   - c = 0: k(c) = 0 (here W = 73,440, and the formula below would give 288);
   - c is one of the 73,440 cosets of the vectors of norm 4: k(c) = 0 (here W = 9,952, and the formula would give 40);
   - every other c: k(c) = (W(c) + 288)/256.

   No coset has k(c) > 32, so the values 288 and 40 identify the two exceptions. (`fpwalsh8` computes modulo 2¹⁶,
   where the value 288 of c = 0 appears as 32, so it tests for c = 0 itself.)
   Programs: `fpjoint` (`gscan.py`, which assembles the minimal shell from the dual shell of C), `fp32v2`/`fpwalsh8`
   (`enum-trivial/`, `walsh8/`), and the reference program `fptop` (`descent-speedup/fptop.c`), which enumerates all
   cosets directly and is used when a fast program fails or overflows.
3. For every saturated 12- and 13-frame of L: compute its complement, the complement invariant, and, if the class is
   in the tables, map C to the stored representative (first-leaf isomorphism, `isoleaf.py`/`leafb.c`, with PARI
   `qfisom` as fallback) and compute the **canonical form of the frame**: the lexicographically smallest image of the
   glue under O(C). Add it to the **records**.
4. If a frame's complement invariant is not in the tables, add the Gram matrix of C to the **queue**
   (self-closure, below).
5. **Self-check**: the canonical form of the frame used to build L must equal the orbit representative itself;
   otherwise the worker stops.
6. **Ownership verdict** (a cross-check, not used for counting): `own` if the frame used is the smallest of all 13- (or
   12-) frames of L in the order (complement invariant, canonical form); `dup` if a smaller frame in the same class
   exists; `other` if a frame with a smaller invariant exists; `higher` if k_max is larger than k.
7. **Record lookup**: before building, the canonical form of the representative is looked up in the records; if it is
   there, the lattice has already been scanned from another frame and the row is written as `skip` without a scan.

The records only save time. The list is counted by distinct fingerprints of scanned lattices, not by verdicts or
records.

**Order of writes.** A worker writes queue → output row → record → done marker on its disk (`drive.py`), and uploads
rows before records (the upload script of the research repository, not in the snapshot), so that a record never exists
without its row. A task with an unresolved row gets no done marker and is retried. This order holds from phase 2 on.
During phase 1 the record was written, and uploaded, before the output row; this is why the skipped rows of phase 1
were scanned again (3.2).

### 2.6 Self-closure of the complement classes

The tables started from the complement classes met in a census of random-walk samples (`census.py`): 16 classes of
rank 19 for k = 13 and 198 classes of rank 20 for k = 12. Whenever a scanned lattice had a frame whose complement was
not in the tables, the complement entered the queue, a table was built, and its orbits were enumerated. This was
repeated until the queue stayed empty. At the end there were 20 classes for k = 13 and 531 for k = 12 (`cleanup/table-invs.json`).

Self-closure does not prove that every complement class was found. A lattice whose 12- and 13-frames all have
complements outside the tables is not built; such lattices are the target of the cleanup (2.8).

### 2.7 Random-walk census

A random walk on 2-neighbours (`enum-trivial/nb.py`, `random_step`) moves between rootless even unimodular lattices of
dimension 32. It picks a coset c ≠ 0 of L/2L with q(c) = 0 uniformly and rejects it when the neighbour has roots (k(c) ≥ 1), so its
stationary distribution is proportional to nb(L)/|Aut L|, where nb(L) = 2³¹ + 2¹⁵ − 1 − Σ_{k≥1} a_k is the number of
rootless 2-neighbours. nb(L) is within 4·10⁻⁴ of 7.341·10⁸ for the walk rows and at most 9.705·10⁸ (BW32) on S. Each step is one sample: the sample is
fully scanned and its fingerprint recorded. Samples with Aut L = {±1} outside S, with their Gram matrices, are the
`walk` rows.

The census served two purposes: to seed the complement classes (2.6) and to test the model of the walk. The number of
pairs of samples with the same fingerprint (65,050; expected 65,068 ± 255 for independent samples, Σ_L π(L)² · T(T−1)/2) and the number of samples in S
(7,425; expected 7,417 ± 86) agree with the model. An earlier version gave 65,275 from T²/(4m), which counts the
mass of S as if its lattices had |Aut L| = 2. Consecutive steps are not independent, so this is a consistency check
only. The weights were computed from the NTAL rows and the walk rows (`π ∝ nb/|Aut|`).

### 2.8 Cleanup

The cleanup runs the same walk and keeps a sample only if phases 1 and 2 cannot build it, that is, if it has no
saturated 12- or 13-frame whose complement class is in the tables (`cleanup/t1walk.py`). The decision has two stages:

1. a fast witness (`make_probe.py`, `witness.h`): stop at the first coset with exactly 12 or 13 lines, output the lines,
   and check in integers that they lie in one coset and are pairwise orthogonal of norm 8;
2. a check that the frame is saturated (the complement has determinant 2^(k+2)), and that its complement invariant is
   in the tables (`cleanup/table-invs.json`). If no witness passes, a full scan decides (`t1check`, or `fptop` on
   overflow).

The number of lattices that the enumeration cannot build, d, is known exactly once phases 1 and 2 are over:
d = 10,900,939 minus the number of distinct lattices with Aut L = {±1} found. For planning, the run assumed that the
component of the walk is the whole set of extremal lattices, that nb(L) is constant (it varies by less than 4·10⁻⁴ on
the walk rows, 2.7), and that samples are independent. Then a sample hits a given lattice with Aut L = {±1} with
probability 1/(2m), 2m ≈ 1.10 × 10⁷, and collecting all d of them takes 2m·H(d) samples on average (H the harmonic
number). Note that 2m is not the number of classes, and that consecutive samples are not independent and connectedness
is open (paper, Section 4), so this was only an estimate of the run time. The cleanup was stopped when the count of
lattices found made the mass complete.

### 2.9 Final check

`completeness/verify.py`, in five steps (index → reps → check → spot → final):

1. **index**: read every output row, Gram file and S; check that each fingerprint is the SHA-256 of its frame
   distribution and that no row is marked bad.
2. **reps**: group the rows by fingerprint; check that rows with the same fingerprint agree on four quantities: a
   64-bit SHA-1 hash of the whole frame distribution (a second hash, independent of the fingerprint), k_max, a_12 and
   a_13 (this compares different scanning programs); choose one representative per fingerprint. The frame
   distributions themselves are not compared entry by entry.
3. **check**: rebuild each representative's Gram matrix from its row and check it is integral, symmetric, even,
   positive definite, of determinant 1 (PARI `matdet`), and has no vector of norm ≤ 2 (LLL, then `qfminim(G, 2)`).
4. **spot**: group the representatives outside S by origin, that is, by the complement class (k and class) or by the
   Gram file that their Gram matrix comes from; for the first of each group in the order of fingerprints, recompute the
   fingerprint with the reference program `fptop` and compare it with the row. A class from which no representative
   was chosen has no group, so the number of groups is smaller than the number of classes and files. This catches a table of the wrong version.
5. **final**: weight 1/|Aut L| for representatives in S and 1/2 for the others; compare the exact rational sum with
   m = 1310037331282023326658917/238863431761920000 (King 2003, Table 1, the row of the empty root system). Report the
   count and `complete` if the sum equals m and no step found a violation. If the sum exceeds m, it is reported as a
   separate error (two isometric lattices with different fingerprints).

The output of the two clouds was checked in two parts and merged by the union of fingerprints, not by adding counts
(`completeness/merge.py`). The merge checks one more identity: twice the mass missing from the first part equals the
number of fingerprints found only in the second.

### 2.10 Software

The cloud runs used the packages of Debian 12 (x86-64): Python 3, NumPy, cypari2 with PARI/GP, and gcc for the C
programs, installed with `apt-get` from the Debian 12 archive when each machine started: Python 3.11.2, NumPy
1.24.2, python3-cypari2 2.1.2 with PARI 2.15.2, and gcc 12.2.0. Note that the machines did not log the installed
versions; these are the versions of the Debian 12 archive at the time, which during the runs changed only by security
updates of the Debian revision. The tests of the descent programs were also run with these versions, unpacked from the
signed Debian package index. The snapshot was tested again with Python 3.13, NumPy 2.5,
cypari2 2.2.9 (PARI 2.19.1) and gcc 13 (`code/README.md`). The fast
scanners need AVX-512 (BW and VPOPCNTDQ). `fptop` has a portable fallback. Exact rational arithmetic uses Python
`fractions`.

### 2.11 Reproducing

The code is in `code/` (a snapshot of the research code without its history, listed in `code/MANIFEST.sha256`;
build and layout in `code/README.md`). The production entry points are `budget10k/worker.py` for the descent (it
checks its C frame operations against `descent-driver/frames.py` every 50 frames) and `halfwalk/runner.py` for the
cleanup.

**Small example (about 3 minutes on one core).**

```sh
cd code
sh descent-driver/build.sh
sh examples/class2/run.sh
```

It builds the table of the k = 13 complement class 2, enumerates slice 30 of 84 of its glue orbits (76 orbits), runs
the descent driver on them, and runs the final check on the output together with the three lattices of S that occur
among them. `examples/class2/compare.py` compares the result with `examples/class2/expected/`: the fingerprint and
verdict of each of the 76 rows, and the final check (76 distinct lattices, 3 of them in S, mass 73/2 + 3/4 = 149/4,
no problem). The verdict is `"complete": false`, since the example holds 76 of the 11,044,268 classes.

**A whole phase.** Run the chunks of the task lists (one line per chunk: class, k, chunk bounds) with
`descent-driver/dworker.py` through `budget10k/worker.py`; a chunk is retried up to three times. Rows, records and done
markers are files, so the outputs of several machines are merged by copying them into one directory. This needs the
class tables of all complement classes. They are not distributed (about 5 GB) but rebuilt from their Gram
matrices: `tables/classes-k13.jsonl` and `tables/classes-k12.jsonl` list the 20 and 531 classes, and
`python3 tables/rebuild.py OUT` rebuilds the tables. It compares the invariants of all 551 rebuilt tables, and for 503
of them (all 20 for k = 13, 483 of 531 for k = 12) also the SHA-256 of the production files; for the other 48 the
SHA-256 of the files was not kept (`code/README.md`, "Rebuilding the class tables").

**The final check.** `completeness/verify.py` reads the outputs of the search: the rows of the descent (with `fp`,
`hist0`, `top` and the lines of the frames), the Gram files and the fingerprints of S (`completeness/final-config.json`).
These outputs, about 47 GB, are not published; they are produced again by running the phases as above. The published
list of record A has another format (`gram_lower` and `a`), and is checked by the verification kit of record A
(`verify/kit.py`), not by `verify.py`. The small example above runs `verify.py` on its own outputs.

## 3. Scale, checks and limits

### 3.1 Machines

| Use | Provider | Machine | vCPU each | Number | CPU |
|---|---|---|---|---|---|
| Phases 1 and 2 | AWS (Spot) | c7a.8xlarge | 32 | 8 | AMD EPYC, Zen 4 |
| Phases 1 and 2 | Google Cloud (Spot) | c3d-highcpu-16 / c3d-highcpu-8 | 16 / 8 | 3 / 2 | AMD EPYC, Zen 4 |
| Random-walk census | Google Cloud (Spot) | c3d-highcpu | 16 | up to 64 vCPU in all | Zen 4 |
| Cleanup | AWS | c7a | — | 8 | Zen 4 |
| Final check | AWS | c7a.16xlarge | 64 | 1 | Zen 4 |

Phases 1 and 2 ran on up to 320 vCPU at the same time (256 on AWS, 64 on Google Cloud). One single-threaded worker
process ran per vCPU.

### 3.2 Size and time

| Step | Work | Result | CPU time |
|---|---|---|---|
| Phase 1 (k = 13) | 20 complement classes; 3.44 × 10⁷ glue orbits (rows, incl. `skip`); 1.21 × 10⁷ full scans | 9,192,673 distinct fingerprints | 3,640 worker hours |
| Phase 2 (k = 12) | 531 complement classes; 3.92 × 10⁸ glue orbits; about 2.6 × 10⁶ full scans (0.67 % of the orbits) | 1,814,898 new fingerprints with Aut L = {±1} | 837 worker CPU hours |
| Random-walk census | 1,196,660 samples, about 4.6 s each on c3d | 1,126,778 distinct lattices with Aut L = {±1}; all also found by phases 1–2 | about 1,500 vCPU hours |
| Cleanup | 1.93 × 10⁷ samples with the final decision (and 8.5 × 10⁶ with an earlier one), about 0.14 s each | 1 lattice | 1,409 worker CPU hours |
| Final check | rebuild and check 10,605,751 representatives on one c7a.16xlarge, and 329,313 more on four local cores; spot check of 338 lattices, one per origin (2.9, step 4), and of 50 in the local part | `complete` | 8,260 s on 64 vCPU, plus the local part |

The worker hours of phases 1 and 2 are summed from the done markers of the tasks (time of building, enumerating and
scanning, one process per vCPU): phase 1, 22,009 tasks, 3,640 hours (3,705 hours counting the 1,736 tasks that were
finished twice); phase 2, 20,659 tasks, 906 hours, against 837 hours of worker CPU time summed from the workers'
reports. The whole production run (phases 1 and 2, cleanup and final check) used about 8,300 vCPU hours of machine
time (the cost ledger divided by the unit price per vCPU hour). Note that machine time is larger than worker time:
it also counts vCPUs left idle at the end of a phase, the exchange of records between the clouds, and attempts that
failed and were retried. One full scan takes about 0.5–1 s of one Zen 4 core; one
orbit row costs about 3.4 s of CPU on c3d including the building and the frames, and a `skip` row costs almost
nothing.

Rows of record A with Aut L = {±1}, by `source` (counted on all rows of the published list; the rule is in 2.1):

| `source` | Rows |
|---|---|
| `frame-13` | 8,148,782 |
| `frame-12` | 1,625,378 |
| `walk` | 1,126,778 |
| `cleanup` | 1 |
| **Total** | **10,900,939** |

The same lattices, counted by the step where their fingerprint first appeared during the run (phase 1, re-scan of
skipped rows, phase 2, cleanup; from the counts of the run, not from `source`):

| First found in | Lattices |
|---|---|
| Phase 1 (`frame-13`) | 9,079,168 |
| Re-scan of skipped rows of phase 1 (`frame-13`) | 6,872 |
| Phase 2 (`frame-12`) | 1,814,898 |
| Cleanup (`cleanup`) | 1 |
| **Total** | **10,900,939** |

The re-scan row is the sum of three passes (6,707 + 164 + 1). The census is not a row of this table: every lattice it
found was also built by phase 1 or 2. The difference between the two tables comes from the order of 2.1: a lattice
found in phase 1 and sampled by the census is a `walk` row, not a `frame-13` row. So `frame-13` (8,148,782) is phase 1
with the re-scan (9,086,040) minus the 937,258 census lattices first found there, and `frame-12` (1,625,378) is
phase 2 (1,814,898) minus the 189,520 census lattices first found there; 937,258 + 189,520 = 1,126,778 is the census. Source of the first-appearance counts: the per-step counts of the run, made
when phase 2 was complete (union of the output fingerprints, in the order phase 1, first re-scan, phase 2, second
re-scan).

**Re-scan of skipped rows.** A row is skipped when its canonical form is in the records. In phase 1, with the earlier
order of writes (2.5), if a worker stopped after it had uploaded a record but before the output row, the lattice was lost from the output, and later rows of other frames
of the same lattice were skipped. Such rows were found by comparing the records with the output rows and were scanned
again. This is a known weakness of the record lookup; it can only make the list incomplete, which the mass check
detects.

### 3.3 Checks

`completeness/verify.py` (2.9) and the verification kit of record A test the four facts of the paper to the extent
given in section 1; for (V3) the comparison with the classification is a separate program (below). Further checks, none of them needed for the proof (paper, Section 8.5, (K1)–(K11)). "Run" is the ID used in the paper:

| Check | What it compares | Result |
|---|---|---|
| Mass and count | Σ_S 1/\|Aut L\| + (N − 143,329)/2 = m | exact |
| Merge identity | 2 × (mass missing from the AWS part) = fingerprints found only in the Google Cloud part | 295,188 = 295,188 |
| Same fingerprint, same invariants | step 2 of 2.9: rows with equal fingerprints from different programs (descent scanners, the walk program, the program used for S), compared on the SHA-1 hash of the frame distribution, k_max, a_12 and a_13 | no disagreement in any of the four, in the AWS part and in the local part (477,087 rows, 472,642 fingerprints) |
| Self-check of each built lattice | canonical form of the frame used = orbit representative (2.5, step 5) | every row |
| Verification kit on all rows, run `kit-full-1` | the four checks of record A, `kit.py --fast` (check 1 by `extremal.c`), a recomputed by `verify/frames.c` for 100 random rows (seed 1) | every check passed on 11,044,268 of 11,044,268 rows; 3.9 hours on 4 cores |
| Rows of S against the classification | for the 143,329 rows with \|Aut L\| > 2: one row for each classified lattice (key: `label_v2`), same order, Gram matrix equivalent by an integer matrix of determinant ±1, generators carried over (`paper/tools/s_rows_check.py`) | 143,329 of 143,329 for each condition |
| a recomputed, run `rescan-1` | the 100,000 rows with the smallest SHA-256(`rescan-1` ‖ fingerprint); a from the Gram matrix of the row, by the production full scanner `fpwalsh8` (compared at start with the reference program on test lattices) | 100,000 agree, 0 disagree; 0.63 s per row, 38 minutes on one c7a.8xlarge |
| a recomputed, run `frames2s1-0` | 29,665 rows: with the labels divided into 512 classes by SHA-256, all 21,416 rows of class 0 and the first 8,249 rows of class 1, where the run reached its time limit; a from the Gram matrix of the row, by `framepairs`, a program written separately in C without libraries, which counts pairs of lines of norm 4 and does not use the Walsh sum | 29,665 agree, 0 disagree; about 2 s per row, 36 minutes on one c7a.8xlarge |
| a recomputed, earlier sample | 10,579 rows drawn uniformly, reference program | 10,579 agree |
| Linear identities | F₁, F₂, F₃ of the paper (Σ k a_k, Σ C(k,2) a_k, Σ C(k,3) a_k), from the stored a of every row | all 11,044,268 rows satisfy them |
| Aut L = {±1} certified, run `aut-cert-1` | the 300 rows with \|Aut L\| = 2 with the smallest SHA-256(`aut-cert-1` ‖ fingerprint); colours of the lines of norm 4, without the classification of S | 300 certified, 0 failures; 38 s per row |
| Extremality by a verified checker | 1,000 rows drawn uniformly (seed 1); the checker proved correct in Lean | 1,000 accepted |
| Fingerprints recomputed (one per origin) | step 4 of 2.9, reference program: 338 lattices in the AWS part of the list and 50 in the local part | no disagreement |
| Fingerprints recomputed (stratified) | reference program; strata: (k, complement class), and (Gram file, k_max) for the rows from files; from each stratum the rows that were found only once first, then in the order of fingerprints: at most 90 per stratum in the AWS part (17,032 lattices), at most 10 in the local part (480) | no disagreement |
| Interrupt test | a test of the research repository (not in the snapshot): interruptions and failures of a worker at the steps of the write order, with stand-in tables | no lattice lost |
| Walk model | pairs with equal fingerprint, hits in S (2.7) | 65,050 vs 65,068 ± 255; 7,425 vs 7,417 ± 86 |
| The lattices found by the cleanup and by the re-scan | Aut L = {±1} checked directly, by a refinement of the lines of the largest frames until it is discrete (with connectedness and rank 32 mod 3), and by a second program written separately | Aut L = {±1} for both. Note that PARI `qfauto`, the usual program for this, does not finish on these lattices: with PARI 2.15.4 on one core it was stopped after 58 minutes for each of the two, which is why the refinement of lines is used |
| Literature | every extremal lattice of dimension 32 found in the literature has its fingerprint in X | 105 of 105 |


### 3.4 Limits

- **The search is not shown to be exhaustive.** Phases 1 and 2 build only lattices with a saturated 12- or 13-frame
  whose complement class is in the tables. The tables were closed under self-closure, not proved complete. Lattices
  with k_max ≤ 11, with only unsaturated 12- or 13-frames, or with frames only of complement classes outside the tables
  are reached only by the walks. Completeness of the list comes from the mass, not from the search.
- **Example of a lattice out of reach of the enumeration.** One lattice with Aut L = {±1}, L₁₁ (label 32.2.11.224.1), has
  k_max = 11: it has no frame of size 12 or 13. It was found only by the cleanup (paper, appendix "Lattices of particular interest"). Note that the Fano plane does not single it
  out: √2J appears in the frames of size 11 of every lattice tested (3.5).
- **Fingerprint program.** The proof assumes that the production scanners compute the frame distribution of the Gram
  matrix they are given. If two isometric entries had different fingerprints, one class would be counted twice; the
  mass could then still be right only if classes of the same total weight were missing. This is checked by sampling
  (3.3), not for every entry (the reference program takes about 8 s per lattice, so all entries would
  take about 2.4 × 10⁴ core hours).
- **The automorphism groups of the trivial part** are not computed one by one; they follow from the classification of
  S and the fingerprints (paper, (V3)). The run `aut-cert-1` certifies them directly for a sample of 300.
- **Records and verdicts** are not used for counting. A wrong record can only lose a lattice from the output, which the
  mass check would show as a shortfall.
- **External inputs**: King's mass, recomputed by our own inclusion–exclusion; PARI's exact determinant and short
  vector enumeration.

### 3.5 Computations for the lattice L₁₁

The paper, appendix "Lattices of particular interest", cites this record for four finite computations on L₁₁
(label 32.2.11.224.1, the only lattice with Aut L = {±1} and k_max = 11). None of them is used in the proof of the
main theorems. The programs of the last row are in the code snapshot (`code/fano-all/`, with the modules it imports
from `code/fanosib/`, `code/eleven/` and `code/two32/`); those of the first three rows are in the research repository.

| Computation | Method | Result |
|---|---|---|
| Aut L₁₁ = {±1} | the check of 3.3 for the lattices of the cleanup: profiles of the 2,464 lines of the frames of size 11, connectedness of the graph of non-orthogonal lines, rank 32 modulo 3 | Aut L₁₁ = {±1} |
| √2J in each frame of L₁₁ | for each of the 224 frames of size 11: the complement H (rank 21, determinant 2¹¹) of the 2-neighbour, its 75,735 lattices T with 2H ⊂ T ⊂ H and T/√2 integral unimodular, the lines of norm 4 in each T | in every frame, the T with the fewest lines have 42 lines and root system A₃⁷ (10,074 to 23,450 of them), so H contains √2J |
| The other gluings of C₀ | the complement C₀ of the frame with six vectors of norm 2 in 2H^#; all gluings with √2D₁₁ that give an extremal lattice, up to a subgroup of the stabiliser (lexicographically least representatives) | 21,609 orbits; L₁₁ is one, each of the other 21,608 has a coset with exactly 12 or 13 lines |
| Frames of size 11 in other lattices, run `fano-all` | 154 frames: two frames of size 11 from each of the 71 NTALs with k_max = 11 (\|Aut L\| from 4 to 324) and from 6 TALs drawn at random (k_max = 12 for two, 13 for four), namely the two cosets of L/2L with k(c) = 11 that have the smallest numbers in the basis of the row; for each, the same count as in the second row | √2J in H for all 154 (8,324 to 23,390 lattices T with 42 lines); in every H the fewest lines is 42, always with root system A₃⁷; about 40 minutes on 4 local cores |

J is the odd unimodular lattice of dimension 21 obtained by gluing A₃⁷ with the quaternary code of the Fano plane.
The root system A₃⁷ forces this code: the binary image of the glue code is the simplex code of dimension 3, and the
lift is unique up to signs and permutations.

**Method of the last two rows in detail.** A frame of size 11 is read off a coset c of L/2L with k(c) = 11 (the full
scanner of `verify/frames.c`, extended to write out such cosets): its 11 lines are x ± y for the orthogonal pairs x, y
of vectors of norm 4 with x + y ∈ c. With E₁, …, E₁₁ the lines, u_i = E_i/2, M = {x ∈ L : (x, E₁) ∈ 2ℤ} and
U = M + ℤu₁, the lattice H is the orthogonal complement of the u_i in U. The form on H/2H modulo 2 is alternating
with a radical of dimension 11, so the T are the preimages of the Lagrangian subspaces of the 10-dimensional
quotient; they are listed once each, as a subspace S of a fixed 5-dimensional X with a symmetric map S → S*. For each
T the lines of norm 4 are counted; when there are 42, the graph of non-orthogonal lines is split into components (7
of 6 lines each, which is A₃⁷). On L₁₁ the program gives the same counts as the second row.

**Reproducing the last row.**

```sh
cd code
gcc -O3 -march=native -fopenmp -o fano-all/f11 fano-all/f11.c -lm
python3 fano-all/fanocheck.py ROWS.jsonl 2 > results.jsonl     # needs SciPy
```

ROWS.jsonl holds the 77 rows in the format of record A (`label`, `gram_lower`, …); `results.jsonl` has, for each
lattice and frame, the number of the coset, the number of T with root system A₃⁷, the fewest lines, and the number of T
with that many. The program `f11` keeps the eight cosets with k(c) = 11 that have the smallest numbers, whatever the
number of threads, and `fanocheck.py` takes the first two of them. The number of a coset is Σ (x_i mod 2) 2^(i−1) for its
coordinates x_1, …, x_32 in the basis of the row. `code/fano-all/results.jsonl` is the output of this run (29 December
2026); three runs of `f11 4` on L₁₁ gave the same eight cosets.

## 4. Use of AI

This section summarises the paper, appendix "Use of AI", for the computation; the two must agree.

**Who did what.** The author chose the problem and the claims, approved every computation that costs money (scale and
upper limit stated in advance), decided between the options at each design point, and accepts the result on the
basis of the four facts of the paper. The programs, the runs and the drafts of the texts were made with AI tools:

- **Claude (Anthropic; Opus 5.5 and Opus 5.6), through Claude Code**: design and implementation of the programs,
  operation of the cloud runs, the checks, and drafts of the paper and of this record. Work was split into parallel
  sessions with separate tasks, for example one session ran the computation, one watched costs and stopping
  conditions, one kept the figures, and one audited the process.
- **Codex (OpenAI; mainly GPT-6.3 Astra and GPT-6.2 Sol)**: methods that make the scan of L/2L faster, and independent reimplementations and checks, as a second implementation beside the one being checked. Examples: the witness of the cleanup decision, the program that
  confirmed Aut L = {±1} for the two lattices found outside the main output, and speed-ups that were taken over only
  when their output agreed with the existing program.
- **ChatGPT (OpenAI)**: occasional use, in an auxiliary role.

**Rules for accepting a computation.**

1. Before a program enters a production run, its output must agree with the previous program, or with the reference
   program, on a fixed test set; the agreement is recorded with the change.
2. Changes to the workers, the write order, the launch scripts or the scanners pass the interrupt test and a review by
   a separate session before they are used.
3. A lattice is called new only after its fingerprint is compared with S and with the known outputs. For the rows of
   the search this also gives the group: a lattice whose fingerprint is not in S has Aut L = {±1} by Theorem 1.2 of
   the paper, and no group is computed row by row. Aut L was computed directly for the two lattices found outside the
   main output, by the cleanup (L₁₁) and by the re-scan (section 3.3).
4. Figures in reports come from one program of the research repository, which records for each figure its formula,
   inputs and time.
5. The final verdict is the exact mass check; no estimate or sample replaces it.

**What was not used.** No step of the proof relies on an AI model's judgement: the facts about the rows are
checked by programs in exact arithmetic, to the extent given in section 1, and the rest rests on the proofs of the paper
(Theorem 1.2, the lemmas on the frame distribution) and on King's mass. The programs are in the code snapshot and the
verification kit. The conversations and prompts are not
published.

**Human understanding.** The author has checked and understood the statements of the main theorems and the overall
structure of the completeness proof. The author has not checked every detail of the proofs or of the code. (Same
text as the paper, appendix "Use of AI".)

