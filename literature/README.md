# Lattices of the literature in the list

For every extremal even unimodular lattice of dimension 32 that is named individually in one of the sources that we could
read, these tables give the row of the list that it is, and the evidence. `sources.csv` lists 22 sources: 17 were read at
the cited place, 2 are known through another source, and 3 could not be obtained. Of the 19 that were read or are known, 16
name individual lattices: together 105 pairwise non-isometric lattices, all in the list, 40 with |Aut L| > 2 and 65 with
Aut L = {±1}. The other three (BCDYY25, Oze86, Kin03) state aggregate facts that agree with the list. The three that could
not be obtained (BR96, GH99, KV91) are not compared, and the lattices that they name are not identified here
(rows with status `not identified`). By the classification each of them is a row of the list; for example, the seven
lattices of neighbour defect 12 of BR96 are among the 62 rows with k_max = 20, but which seven cannot be decided without
the source. The comparison is not used in the proof of the classification.
PSQ97 states that each of its three new codes gives one of the two lattices with an automorphism of order 31, without
saying which: C~31,1 and C~31,2 give BW32, and C~31,3 gives QR32.
It was read after version 2026-12-29.50 of the paper, whose Appendix A still counts it among the sources not obtained.

| File | One row per | Columns |
|---|---|---|
| `sources.csv` | source | `source` (key, used in the field `literature` of the rows), `citation`, `locus`, `read` (`read`: the cited place was read; `via`: known through another source; `not obtained`), `object` (what the source lists), `claimed` (how many lattices it names), `rows`, `identified`, `lattices` (distinct), `status` |
| `occurrences.csv` | lattice named in a source | `source`, `locus`, `object` (as named there), `status` (`identified`, `not identified`, `aggregate`), `method`, `fingerprint`, `label_v2`, `evidence` |
| `lattices.csv` | distinct lattice | `fingerprint`, `label_v2` (the label in the earlier database, empty if Aut L = {±1}), `label_prefix` (the first four fields of the label), `aut_order`, `k_max`, `a_kmax`, `names`, `sources`, `objects` |

Lists inside a cell are separated by ` | `. The catalogue `NS` has several pages for three of the
lattices; the tables have all 25 pages, the field `literature` of the rows (data 2026-12-29) one page for each lattice.
The key to the rows of the list is `fingerprint`: it is different for all
11,044,268 rows. For example, this prints the label and the entry of each sample row that occurs in a source (run it in
the directory that contains `data/` and `literature/`):

```python
import csv, json
lit = {r["fingerprint"]: r for r in csv.DictReader(open("literature/lattices.csv"))}
for row in map(json.loads, open("data/sample/lattices.jsonl")):
    if row["fingerprint"] in lit:
        print(row["label"], lit[row["fingerprint"]]["sources"])
```

| `method` | Meaning |
|---|---|
| `isometry` | an integral isometry to a Gram matrix given by the source |
| `code` | the code of the source is equivalent to the code from which our lattice is built, by canonical forms |
| `classification` | the source and our lists classify the same family completely, and an invariant that separates the family agrees value by value |
| `invariants` | agreement of invariants only |
| `fingerprint` | the lattice was built from the data of the source and checked to be extremal; exactly one row of the list has its fingerprint |
| `group` | a computation in Aut L of the rows decides it |
| `count` | forced by the number of lattices that the source states, given the other rows |

A name such as `scripts/order68.py` in the field `evidence` is a program of the development repository. These programs are
not included; the text beside the name says what was computed.
