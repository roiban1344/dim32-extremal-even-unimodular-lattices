# Classification of the extremal even unimodular lattices of dimension 32

[日本語](README.ja.md)

There are exactly **11,044,268** isometry classes of extremal even unimodular lattices of dimension 32, that is,
of even unimodular lattices of dimension 32 without vectors of norm 2. This repository holds the paper that proves
it, a verification kit that checks the list without any of the programs that produced it, the format of the data,
the comparison with the literature, a partial formalization in Lean 4, the programs of the search, the computation
record and the source of the database site.

| | |
|---|---|
| Database (search and one page per lattice) | <https://math.roiban1344.com/extremal32/> |
| The list and the verification kit (Zenodo) | <https://doi.org/10.5281/zenodo.25716020> |
| Computation record and the programs of the search (Zenodo) | <https://doi.org/10.5281/zenodo.25716515> |

The list itself (14 files, 3.1 GB) is on Zenodo, not in this repository.

## Contents

| Path | Content |
|---|---|
| [`paper/`](paper/) | The paper, pdfLaTeX source, with a Japanese translation in `paper/ja/`. `make public` builds it ([paper/README.md](paper/README.md)) |
| [`verify/`](verify/) | The verification kit: extremality, distinctness of the fingerprints, the orders of the automorphism groups, and King's mass ([verify/README.md](verify/README.md)) |
| [`data/`](data/) | The format of a row, a JSON Schema, a sample of 34 rows and readers ([data/README.md](data/README.md)) |
| [`literature/`](literature/) | Lattices of dimension 32 named in the literature and where they are in the list |
| [`lean/`](lean/) | Lean 4 formalization of parts of the proof and a checker for rows |
| [`code/`](code/) | The programs of the search (frame–glue enumeration), with a small example that runs in a few minutes ([code/README.md](code/README.md)) |
| [`record/`](record/) | The computation record: the method, its scale and the checks that were run |
| [`site/`](site/) | The source of the database site |

## Checking the list

```sh
cc -O3 -march=native -fopenmp -o frames verify/frames.c -lm
cc -O3 -march=native -o extremal verify/extremal.c -lm

# the sample in this repository (34 rows, about 7 minutes on 4 cores)
python3 verify/kit.py --partial --frames ./frames --recompute all --threads 4 \
    data/sample/lattices.jsonl > out.txt
diff out.txt verify/expected/sample.txt

# the full list from Zenodo: the four checks, with the frame distribution recomputed for 100 random rows
python3 verify/kit.py --fast ./extremal --frames ./frames --recompute 100 --threads 4 lattices*.jsonl.gz
```

To find a lattice of your own in the list, give any Gram matrix of it to `verify/identify.py`
([verify/README.md](verify/README.md#looking-up-a-lattice)).

## Licenses

Programs are under the Apache License 2.0 ([LICENSE](LICENSE)); data, results and text, including the paper, are under
CC BY 4.0 ([LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)). [LICENSES.md](LICENSES.md) says which applies to which file.

## Citing

Please cite the paper and the Zenodo record of the list: <https://doi.org/10.5281/zenodo.25716020>.
[CITATION.cff](CITATION.cff) has the details.

## Japanese version

[README.ja.md](README.ja.md) is a direct translation of this file. When one of the two is changed, the other is changed
in the same commit.

## Earlier version

An earlier, partial version of this work is in
[rank-32-extremal-even-unimodular-lattices](https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices),
which is kept as it was and archived.
