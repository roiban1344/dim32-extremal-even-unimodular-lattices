# The list of extremal even unimodular lattices of dimension 32: format of the data

The full list is the files `lattices-00.jsonl.gz` … `lattices-13.jsonl.gz` of the data record
([doi:10.5281/zenodo.25716020](https://doi.org/10.5281/zenodo.25716020), 3.3 GB); this
directory has 34 of its rows in `sample/lattices.jsonl`.

There are 11,044,268 isometry classes of extremal even unimodular lattices L of dimension 32. The list has one row
for each. For 10,900,939 of them Aut L = {±1}; for the other 143,329 the row also has generators of Aut L.

## Files

| Path | Content |
|---|---|
| `lattices-NN.jsonl.gz` (in the data record, NN = 00 … 13) | The list: one JSON object per line, one line per isometry class, in the order of the labels (see [Order of the rows](#order-of-the-rows)), at most 250 MB per file |
| `members.tsv` (in the data record) | The gzip members of these files, one line per member, four integers separated by tabs: the number of its first row (counted from 0 over all files), the file number NN, and its offset and length in the file in bytes. For reading 64 rows without the rest of the file |
| `SHA256SUMS` (in the data record) | SHA-256 of the files `lattices-NN.jsonl.gz` and `members.tsv`, in the format of `sha256sum`; check with `sha256sum -c SHA256SUMS` |
| `sample/lattices.jsonl` | 34 rows of the list (see [Sample](#sample)) |
| `lattice.schema.json` | JSON Schema (draft 2020-12) of a row |
| `check_rows.py` | Checks rows in exact arithmetic; Python standard library only |
| `make_row.py` | Writes a row from a Gram matrix and a frame distribution; needs `cypari2` |
| `examples/` | Readers for Python, Sage, PARI/GP and Magma |

## Fields

Every row has these fields, in this order. All numbers are JSON integers.

| Field | Type | Meaning |
|---|---|---|
| `label` | string | `32.<\|Aut L\|>.<k_max>.<a_(k_max)>.<i>`; see [Labels](#labels) |
| `number` | integer | The position of L in the list, from 1 to 11,044,268; see [Order of the rows](#order-of-the-rows) |
| `aut_order` | integer | The order of Aut L. For BW32 it exceeds 2^53: use a reader with exact integers (beyond 2^53, arithmetic with floating-point numbers, as in JavaScript, can lose digits) |
| `two_rank` | integer | The 2-rank of Aut L: the largest r such that Aut L contains a subgroup (C2)^r. It is 1 exactly when −1 is the only involution, so 1 for Aut L = {±1}. Present in every row (see [Group attributes](#group-attributes)) |
| `element_types` | list of strings | Which of three kinds of elements Aut L contains, in this order: `odd-prime` (an element of odd prime order), `involution` (an involution other than ±1), `square-minus-1` (an element g with g² = −1); see [Group attributes](#group-attributes). `[]` for Aut L = {±1} |
| `k_max` | integer | The largest k with a_k > 0 |
| `a` | list of `k_max` integers | The frame distribution a_1, …, a_(k_max); see [Frame distribution](#frame-distribution) |
| `fingerprint` | string | 32 hexadecimal digits, a hash of `a` |
| `source` | string | The computation that the Gram matrix comes from: `database-v2` (the earlier database of the 143,329 lattices with Aut L ≠ {±1}), `walk`, `cleanup` (random walks on neighbours), `frame-13`, `frame-12` (lattices glued from a frame of 13 or 12 pairs and its complement). Many lattices were found by more than one; the row records the first in this order that found it, and its output gives the Gram matrix. So `source` is not the method that found the lattice first (computation record, 2.1). See [Source](#source) |
| `names` | list of strings | Names used without a reference, for example `["BW32", "Lambda''32"]`; `[]` if there is none (all but 7 lattices) |
| `literature` | list of strings | Where L occurs in the literature, one entry `<source>: <object as named there>` per source and object, for example `"KN93: lattice S1"`; the keys are those of `../literature/sources.csv`. `[]` if L occurs in none of the sources (all but 105 lattices) |
| `gram_lower` | list of 528 integers | The **lower** triangle of a Gram matrix G, row by row: G[1,1], G[2,1], G[2,2], G[3,1], …, G[32,32] |

Rows with `aut_order` > 2 (Aut L ≠ {±1}) also have:

| Field | Type | Meaning |
|---|---|---|
| `label_v2` | string | The label `32.<\|Aut L\|>.<i>` in the earlier database; different for all 143,329 rows |
| `small_group_id` | list of 2 integers | `[order, number]` in the Small Groups Library of GAP; **absent** if the group is not identified there |
| `group_name` | string | A name of Aut L: GAP's `StructureDescription` of the group `SmallGroup(order, number)`, or for a group without `small_group_id` the description recorded in the earlier database; **absent** if neither exists. A name, not a proof of isomorphism; two groups with the same name need not be isomorphic |
| `generators` | list of 32 × 32 matrices | Generators of Aut L, each as a list of 32 rows. They act on columns in the basis of `gram_lower`: x ↦ g x, with gᵀ G g = G |

There are no `null` values: a field that does not apply is absent, and an absent `generators` means Aut L = {±1}.
All 143,329 rows with `aut_order` > 2 have `generators`, so Aut L is given in each of them as a matrix group.
`small_group_id` and `group_name` are there only when the isomorphism type is known in these terms: BW32, for example,
has neither. The paper (Appendix on the groups) describes the large groups, by label.

**Gram matrix.** G is LLL-reduced, even, positive definite, of determinant 1, and has no vector of norm 2. It is one
Gram matrix of L, not a canonical one: two Gram matrices of the same lattice need not be equal.
The earlier database stores the *upper* triangle row by row. The two orders give different matrices. The lower
triangle is the order used by the Nebe–Sloane catalogue and by `SymmetricMatrix` in Magma.

## Frame distribution

Two vectors of norm 8 in the same coset of 2L in L are equal, opposite or orthogonal. So the vectors of norm 8 in a coset
form k orthogonal pairs ±v with 0 ≤ k ≤ 32, and a_k is the number of the 2^32 cosets with exactly k pairs, k ≥ 1. The
numbers a_k do not depend on the basis. As L has 4,844,836,800 vectors of norm 8, Σ k a_k = 2,422,418,400 for every L.

`fingerprint` is the start of the SHA-256 of the text `[[1,a_2],[3,a_3],[6,a_4],…]`: the pairs [k(k−1)/2, a_k] for
k ≥ 2 with a_k > 0, without spaces.

```python
import hashlib, json
pairs = [[k*(k-1)//2, n] for k, n in enumerate(row["a"], 1) if k >= 2 and n]
hashlib.sha256(json.dumps(pairs, separators=(",", ":")).encode()).hexdigest()[:32] == row["fingerprint"]
```

Lattices with different `a` are not isometric. In the full list all `a` are different. So two extremal lattices of
dimension 32 are isometric exactly when their `a` agree, and a lattice can be found in the list by its `a`.

The numbers F_j of the paper (Section 4; for j ≥ 1, 2^j j! F_j is a Fourier coefficient of the Siegel theta series of
degree j) are not a field, because they are computed from `a`: F_j = Σ_k C(k, j) a_k (sum over k = j, …, k_max), and conversely
a_k = Σ_{j ≥ k} (−1)^(j−k) C(j, k) F_j. F_1, F_2, F_3 are the same for every row; F_4, …, F_9 already separate all rows.

## Labels

A label is `32.<|Aut L|>.<k_max>.<a_(k_max)>.<i>`. The first four fields are invariants of L. The last numbers the
lattices that share them, from 1. The order is by (a_(k_max), a_(k_max − 1), …, a_2), compared
lexicographically from the left, smaller first; it has no ties, because the `a` are all different.

## Order of the rows

The rows are sorted by the sequence

    (|Aut L|, k_max, a_(k_max), a_(k_max − 1), …, a_2),

compared from left to right, smaller first. The entries are compared as integers, not as text: |Aut L| = 4 comes before
|Aut L| = 16. Two rows with the same k_max have sequences of the same length, and no two sequences are equal, because
the `a` are all different. So the order is total, and it depends only on the isometry classes: anyone who computes the
invariants again gets the same order. It is also the order of the labels, compared field by field as integers, and the
last field of the label counts up from 1 within each run of rows that share the first four fields.

`number` is the position in this order, counted from 1 over all files: line n of all the files read one after another
has `number` n. The first is the lattice `32.2.11.224.1`, the last, number 11,044,268, is BW32.
(`members.tsv` counts rows from 0, so its first column is the `number` of the first row minus 1.)

Each file is a concatenation of independent gzip members of 64 rows each (the last member of the last file may be
shorter). `gunzip`, `zcat` and Python's `gzip` read such a file as one stream, as any gzip file; a reader that knows
the byte offset of a member can also decompress those 64 rows alone, which is how the website reads one lattice.

## Source

Every lattice of the list was found by at least one of five computations, and many by several. `source` names the
first of these that found the lattice, in this order, and the Gram matrix of the row is taken from its output:

1. `database-v2`: the 143,329 lattices with Aut L ≠ {±1};
2. `walk`: the random walk on neighbours, 1,126,778 lattices with Aut L = {±1};
3. `cleanup`: the lattice found only by the final random walk (one lattice, k_max = 11);
4. `frame-13`: a lattice glued from a frame of 13 pairs and its complement;
5. `frame-12`: the same with 12 pairs.

So `frame-12` marks the lattices with Aut L = {±1}, outside the walk, that no output of the frame-13 computation
contains. Most have no frame of 13 pairs (a_13 = 0). 3,235 have one: the frame-13 computation missed them and the
frame-12 computation found them. `source` says nothing about the order in which the lattices were first found; the
computation record gives that.

| `source` | rows |
|---|---|
| `database-v2` | 143,329 |
| `walk` | 1,126,778 |
| `cleanup` | 1 |
| `frame-13` | 8,148,782 |
| `frame-12` | 1,625,378 |

## Group attributes

Whether Aut L is a 2-group, and which primes divide |Aut L|, follow from `aut_order`, so they have no field. The fields
`two_rank` and `element_types` can be combined with them in a search; there is no field naming a part of the
classification.

Every L with Aut L ≠ {±1} has at least one of the three kinds of `element_types`. Two of them are determined by other
fields: Aut L has an element of odd prime order exactly when an odd prime divides |Aut L|, and an involution other than
±1 exactly when `two_rank` ≥ 2 (as −1 is central, such an involution σ gives the subgroup {±1, ±σ}). `square-minus-1` is
not in general determined by them. It requires 4 to divide the order. If 4 divides the order and −1 is
the only involution, it is forced: a Sylow 2-subgroup then contains an element of order 4, whose square
must be −1. If the 2-rank equals the 2-adic valuation of the order, the Sylow 2-subgroups are elementary
abelian and no element has order 4. These necessary conditions also apply when the rank is absent
and the presence or absence of other involutions is known.

How the values were obtained, for the 143,329 lattices with Aut L ≠ {±1}:

- Aut L ≅ C2 × C2 (67,284 lattices): `two_rank` 2, `element_types` `["involution"]`.
- Aut L cyclic of order 4, 8 or 16, or generalized quaternion of order 8 to 64 (63,499 lattices): `two_rank` 1, `["square-minus-1"]` (−1 is
  the only involution and every element of order 4 squares to it).
- The other 12,546: `element_types` from the conjugacy classes of Aut L in the earlier data (`general-part-groups.tar`
  and `largest-groups.jsonl` of the earlier repository), by the order and the frame shape of a representative x:
  an odd prime order; order 2 with x ≠ −1; order 4 with characteristic polynomial (t² + 1)^16, which for an element of
  finite order means x² = −1. `two_rank` by GAP: from `SmallGroup` for the groups with `small_group_id`, otherwise from
  the permutation action of the generators on the orbits of the basis vectors of norm 4; in both cases on a Sylow
  2-subgroup P, by a search over elementary abelian subgroups up to conjugacy. For the 16 largest groups (BW32 among
  them) the search is done over P/V instead, for V a maximal normal elementary abelian subgroup of P: an elementary
  abelian B ≤ P/V that lifts to an elementary abelian subgroup of P (a linear system over GF(2)) gives rank B + dim C_V(B),
  and the 2-rank is the largest of these. Each of the 16 values equals the rank of an elementary abelian subgroup found
  by a random search; for BW32 (16) it also equals the bound r(O₂(Aut L)) + r(Aut L / O₂(Aut L)) = 6 + 10.

## Reading a row

The files of the list are compressed. The Python and Sage programs read `.jsonl.gz` and `.jsonl` files; for PARI/GP and
Magma, decompress a file first:

```
python3 examples/read.py lattices-13.jsonl.gz
gzip -dc lattices-13.jsonl.gz > part.jsonl
```

To try the programs before downloading the list, use `sample/lattices.jsonl`.

Each program in `examples/` reads a file and prints the label, |Aut L|, k_max and the trace of G for every row. In short:

```python
# Python
import json
row = json.loads(line); g = row["gram_lower"]
G = [[g[max(i,j)*(max(i,j)+1)//2 + min(i,j)] for j in range(32)] for i in range(32)]
```

```python
# Sage (row and g as above)
G = matrix(ZZ, 32, 32, lambda i, j: g[max(i,j)*(max(i,j)+1)//2 + min(i,j)])
gens = [matrix(ZZ, m) for m in row.get("generators", [])]
```

```
\\ PARI/GP: G from the line s
g = eval(Str(strsplit(strsplit(s, "\"gram_lower\":")[2], "]")[1], "]"));
G = matrix(32, 32, i, j, my(m = max(i,j)); g[m*(m-1)/2 + min(i,j)]);
```

```
// Magma: G from the line s
t := s[Position(s, "\"gram_lower\":") + 13 .. #s];
G := SymmetricMatrix(Integers(), eval t[1 .. Position(t, "]")]);
```

The Python, Sage and PARI/GP programs were run on the sample and give the same output. **The Magma code has not been
run**, because we have no Magma licence. Nothing depends on it: the classification, the verification kit
(`verify/kit.py`) and the other readers do not use Magma. What is untested is only the Magma syntax and the way
`read.m` cuts the fields out of a line; the checks that it makes (det G = 1, G positive definite, gᵀGg = G for the
generators) are made for all rows by `check_rows.py` and the verification kit. To test it, run

```
magma file:=sample/lattices.jsonl examples/read.m
```

which should pass every `assert` and print the same 34 lines as `python3 examples/read.py sample/lattices.jsonl`.

## Checking

```
python3 check_rows.py FILE...
```

This checks for each row the fields, the label, that `number` is in range, that `two_rank` and `element_types` agree with `aut_order` as in
[Group attributes](#group-attributes), that G is even, positive definite, of determinant 1 and without vectors
of norm 2, that Σ k a_k = 2,422,418,400, the fingerprint, that every generator is a 32 × 32 matrix of integers and an isometry and one of them is not ±1, and that `label_v2` is
`32.<aut_order>.<i>`; and that no label, `number`, `label_v2` or fingerprint is repeated. It uses integer arithmetic only: positive definiteness and the determinant come from the
leading principal minors (Sylvester's criterion, by fraction-free elimination). It takes about 0.06 s per row with
Aut L = {±1}.

It does not check that `a` is the frame distribution of G, that `aut_order` is the order of the full group Aut L, or that
the list is complete, or that `number` is the position in the list. The verification kit in [`../verify/`](../verify/README.md) checks the
completeness and the order of the list, and recomputes `a` from G.

## Sample

`sample/lattices.jsonl` has 34 rows of the list: 25 lattices with Aut L = {±1} (8 each from `frame-13`, `frame-12`
and `walk`, 1 from `cleanup`) and 9 others, among them BW32. One of the `frame-12` rows has a frame of 13 pairs
(see [Source](#source)). They were chosen to cover the cases, not at random.

```
python3 check_rows.py sample/lattices.jsonl
```

For all 34 rows, `a` was recomputed from the Gram matrix of the row by a full scan of L/2L, and it agrees.

## Table of the groups by order

The paper shows this table only in part. `tables/aut-types-by-order.csv` is the whole table: for each order |Aut L|,
the number of lattices, the number of groups, and the most frequent group with its identifier in the Small Groups Library
and, if there is more than one group, its number of lattices. The cells keep the LaTeX of the paper.

**It covers only part (a) of the paper's Section 6** (12,447 lattices), not all lattices with Aut L ≠ {±1}. Parts (b) and
(c) are not in it, so for small orders the numbers are smaller than those of the whole list: order 4 is absent, and
order 8 has 7,055 lattices here and 8,023 in the list. For the number of all lattices of an order, count the rows by `aut_order`.
