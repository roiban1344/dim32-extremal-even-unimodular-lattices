# Verification kit

Four checks that a list of rows in the format of [`../data/README.md`](../data/README.md) is the complete list of
the extremal even unimodular lattices of dimension 32, up to isometry. They need the list, King's mass and the
theorems named below; they do not need any of the programs that produced the list.

| File | Content |
|---|---|
| `kit.py` | The four checks. Python 3.8 or later, standard library only |
| `frames.c` | Recomputes the frame distribution a from a Gram matrix. C99; OpenMP is optional |
| `frames.py` | The same as `frames.c` in Python with NumPy (no C compiler needed): about 2 minutes per matrix on one core |
| `identify.py` | Gives the fingerprint of a lattice from any of its Gram matrices, to look it up in the list. Reduces the basis by LLL in exact integer arithmetic, then uses `frames.py` (or a compiled `frames.c` if given) |
| `extremal.c` | Check 1 in C (`--fast`): the same algorithm as `../data/check_rows.py`, in 64-bit integers with overflow checks |
| `king_check.py` | Checks King's table (from the arXiv source of [Kin03]) against the mass of II₃₂ and the Siegel–Weil average number of roots, and that its empty-root-system row is m. Standard library only |
| `test_kit.py` | Rows broken on purpose: each must fail the check it breaks, and only that one |
| `expected/sample.txt` | The output of `kit.py` on `../data/sample/lattices.jsonl` (the command below) |

## The four checks

The report starts with check 0, on the form of the rows: the fields, the labels (all different), and, without
`--partial`, that the rows are sorted by (|Aut L|, k_max, a_(k_max), …, a_2) without ties, compared as integers, and
that `number` counts them from 1 (see [Order of the rows](../data/README.md#order-of-the-rows)).

1. **Extremality.** Every Gram matrix G is even, positive definite and of determinant 1, and L has no vector of norm 2.
   Positive definiteness is Sylvester's criterion: the fraction-free (Bareiss) elimination of G computes all 32
   leading principal minors as integers, and each must be positive; the last is det G and must be 1. The absence of
   vectors of norm 2 is a Fincke–Pohst enumeration in integer arithmetic over the same elimination
   (x^T G x = Σ_i y_i² / (D_(i−1) D_i) with integers y_i and the minors D_i), which must find no nonzero x with
   x^T G x ≤ 2. The tails E_i = D_(i−1) Σ_(j≥i) y_j² / (D_(j−1) D_j) are integers
   (D_i E_i = y_i² + D_(i−1) E_(i+1)), so the enumeration needs no fractions. No floating point is used. With
   `--fast BIN` the same algorithm runs in C (`extremal.c`); a matrix whose intermediate values do not fit in 64 bits
   is checked in Python instead.
2. **Distinctness.** For every row, `fingerprint` is the hash of `a` and Σ k a_k = 2,422,418,400, and no two rows have
   the same fingerprint. The frame distribution a is an isometry invariant, so rows with different a are different
   lattices. Whether a is the frame distribution of G is checked by recomputing it with `frames` for rows chosen at
   random (`--recompute N`) or for all rows (`--recompute all`).
3. **|Aut L|.** A row has `generators` and `label_v2` exactly when `aut_order` > 2; `label_v2` is
   `32.<aut_order>.<i>` with i ≥ 1, and no `label_v2` repeats; group attributes are checked for format and
   necessary consistency with the declared order (see the data README); every generator g is a 32 × 32 matrix of integers with gᵀ G g = G, and at
   least one generator of the row is not ±1; and for every row
   with 2 < `aut_order` ≤ 10⁶, the orbit of an integer vector under the generators has exactly
   `aut_order` elements, so the generators generate a group of at least that order. Every row with `aut_order` = 2
   has a fingerprint different from those of all rows with `aut_order` > 2.
4. **Mass.** Σ 1/`aut_order` over all rows equals King's mass of the rootless even unimodular lattices of
   dimension 32, m = 1310037331282023326658917/238863431761920000 [King 2003, Table 1, the row of the empty root
   system], in exact rational arithmetic; there are 11,044,268 rows, 143,329 of them with `aut_order` > 2.

**Why they suffice.** By 1, every row is an extremal lattice. By 2, the rows are pairwise non-isometric. The weight
1/`aut_order` of each row is 1/|Aut L|. For the rows with `aut_order` > 2 this is the classification of the
lattices with automorphisms other than ±1, with their groups (Theorem 1.2 and Section 6 of the paper). Check 3 confirms
that the group is at least as large as stated, for the 143,316 orders up to 10⁶. That it is not larger comes from the
classification, so each row must be one of the classified lattices with the order found there. This was checked outside
the kit, for all 143,329 rows (`paper/tools/s_rows_check.py`, with `label_v2` as the key): the rows and the classified
lattices correspond one to one, `aut_order` is the order in the classification, and the Gram matrix of the row is
UᵀGU for the classified Gram matrix G and an integer matrix U of determinant ±1. A row with `aut_order` = 2 is isometric to none of
those rows by 3, so Aut L = {±1} by the same theorem (every lattice with Aut L ≠ {±1} is one of the 143,329). The mass
formula says that the weights 1/|Aut L| of *all* isometry classes add up to m. The rows are distinct classes with the
right weights, so if their weights add up to m, no class is missing: a missing class would leave a deficit, as every
weight is positive.

The kit does not check: the correspondence of the rows with the classified lattices just described (a separate program, which needs the earlier database), the value of m (King's paper; `king_check.py` checks King's table against two identities that do not use his method, but does not recompute his local masses), Theorem 1.2 of
the paper, and, unless `--recompute all` is run, that a is the frame distribution of G for every row.

## Running

```sh
cc -O3 -march=native -fopenmp -o frames verify/frames.c -lm   # without OpenMP: leave out -fopenmp
cc -O3 -march=native -o extremal verify/extremal.c -lm

# the sample (34 rows): every check except the mass, with a recomputed for all 34 rows (about 7 minutes on 4 cores)
python3 verify/kit.py --partial --frames ./frames --recompute all --threads 4 \
    data/sample/lattices.jsonl > out.txt
diff out.txt verify/expected/sample.txt

# the full list: the four checks, check 1 in C, with a recomputed for 100 rows chosen at random
python3 verify/kit.py --fast ./extremal --frames ./frames --recompute 100 --threads 4 lattices*.jsonl.gz

python3 verify/test_kit.py ./frames ./extremal   # the broken rows, with and without --fast (about a minute)
```

The group-attribute checks do not determine the actual 2-rank, test absence of particular elements,
or identify the group from its generators; the values are metadata subject to the necessary checks.

The report has one line per result, starting with `PASS`, `FAIL` or `INFO`, and the number of the check; timings go
to standard error. The exit status is 0 exactly when no line is `FAIL` (assuming normal completion). Empty input fails, even with
`--partial`; unknown row diagnostics fail check 0 rather than stopping the worker iterator. `--partial` is for a part of the list: the mass
and the counts are then reported, not checked. `--provisional` is only for files written before the labels were fixed:
it accepts labels that end in `x` and 8 hexadecimal digits. The sample and the list have final labels and do not need it.
`--seed S` changes the rows chosen for `--recompute N` (reservoir sampling over the rows in file order, fixed by S).
`--jobs J` sets the number of processes for checks 1–3 (default: all processors).

## Results on the full list

The run `kit-full-1` of the computation record made all checks on all 11,044,268 rows, with `--fast` and with a
recomputed for 100 rows; every check passed. The conditions on `label_v2` (its form, no repetition) and on a generator
other than ±1 were added to check 3 after that run. They were then checked separately on the 143,329 rows with
`aut_order` > 2, and all rows satisfy them. The same holds for the condition that the generators are matrices of integers,
which was added on 29 December 2026. The field `number` was also added after the run. A separate program compared
all rows before and after: they differ only by this field, the order is strict, and `number` counts from 1 to 11,044,268.

## Looking up a lattice

```sh
pip install numpy                       # if NumPy is not installed yet
python3 verify/identify.py < gram.txt
```

prints the fingerprint and a for each Gram matrix in the input (1,024 integers each, in any basis), in about
2 minutes per matrix. It uses `frames.py`. With `frames.c` compiled (above), `python3 verify/identify.py ./frames 4
< gram.txt` does the same in about 15 seconds on 4 cores. The frame
distribution does not depend on the basis, but `frames` does need a reduced one, as it stores coordinates in 16 bits
and bounds its search in floating point. `identify.py` therefore replaces the basis by an LLL-reduced one first, in
exact integer arithmetic (less than a second). When you call `frames` directly, reduce the basis yourself, for
example with `qflllgram` of PARI/GP; for a basis that is too skew `frames` stops with an error.

## Time

Measured on a 2.8 GHz Xeon with 4 cores, `--jobs 4`, on 10,000 rows with Aut L = {±1} (copies of the sample):

| Step | Per row | Full list (11,044,268 rows) |
|---|---|---|
| Checks 1–3, `--fast` | 0.48 ms of wall time on 4 cores (about 1.9 core-ms) | about 1.5 hours on 4 cores (about 6 core-hours) |
| Checks 1–3, Python only | 15 ms of wall time on 4 cores (about 60 core-ms) | about 2 days on 4 cores (about 180 core-hours) |
| Extra for the 143,329 rows with `aut_order` > 2 (generators, orbits) | 10–20 ms; the orbit costs about 0.3 ms per element | about 1 core-hour (from the orders of the earlier database) |
| Check 4 | — | seconds |
| `frames.py` (recomputing a, NumPy) | about 105–160 core-seconds, at most 0.9 GB | |
| `frames` (recomputing a) | about 60 core-seconds | 100 rows: about 25 minutes on 4 cores; all rows: about 1.8 × 10⁵ core-hours |
| Memory | | about 3 GB (the labels and fingerprints of all rows) |

So with `--fast` the full checks 1–4 take about 2 hours on a 4-core workstation; the full recomputation of a needs a
cluster.

`extremal.c` keeps the partial sums Σ_(k≥j) U_ik x_k between steps (Schnorr–Euchner), so a step costs O(1) instead
of O(32), divides exactly by D_i with the inverse of its odd part modulo 2⁶⁴ (checked by multiplying back), and
takes the interval of x_i from a floating-point guess that is then corrected with exact integer comparisons.

## How `frames` computes a

The other vectors of norm 8 in v + 2L, for v of norm 8, are −v and vectors orthogonal to v, so a class of L/2L
holds k orthogonal pairs ±v_1, …, ±v_k of vectors of norm 8. For i < j, x = (v_i + v_j)/2 and y = (v_i − v_j)/2 are
orthogonal vectors of norm 4 in L with x + y = v_i; conversely x + y has norm 8 for orthogonal x and y of norm 4.
So the class holds exactly k(k−1)/2 unordered pairs {±x, ±y} of orthogonal vectors of norm 4 with x + y in it.
`frames` lists the 146,880 vectors of norm 4 (up to sign: 73,440), tests every pair for orthogonality with the exact
integer inner product, counts the pairs in each class of L/2L (the class of x + y is the XOR of the coordinate
parities), and sets a_k to the number of classes with count k(k−1)/2, k ≥ 2. Then
a_1 = 2,422,418,400 − Σ_(k≥2) k a_k. It stops with an error if G has a nonzero vector of norm below 4, if the number of
vectors of norm 4 is not 146,880, if a coordinate does not fit in 16 bits, or if some count is not of the form k(k−1)/2.

This is a separate implementation from the scanners that produced the list: it was written for the kit, uses the
exact inner product instead of parities, and has no SIMD intrinsics. On the sample it gives the a of all 34 rows,
BW32 included. `frames.py` follows the same method with NumPy: it finds the vectors of norm 4 by a breadth-first
Fincke–Pohst search, takes the inner products of whole blocks of vectors at once as float32 matrix products (exact,
as every partial sum is an integer below 2²⁴, which it checks), and counts the classes in 1,024 passes of 2²²
counters. It also gives the a of all 34 sample rows.

PARI/GP's `qfauto` would give |Aut L| as an upper bound independently of Theorem 1.2, but it did not finish within
10 minutes for one row of the sample, so it is not part of the kit.
