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
| The paper (Hexagon) | [hexagon:2612.11235](https://hexagonmath.org/2612.11235) |
| The paper, PDF in English and Japanese | [Release v2026-12-29](https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices/releases/tag/v2026-12-29) |
| The list and the verification kit (Zenodo) | <https://doi.org/10.5281/zenodo.25716020> |
| Computation record and the programs of the search (Zenodo) | <https://doi.org/10.5281/zenodo.25716515> |
| Explainer video of the paper (YouTube, 28 minutes; Japanese version: <https://youtu.be/0HsS9OmGbMU>) | <https://youtu.be/LCGTOqqLnXg> |

The list itself (14 files, 3.2 GB) is on Zenodo, not in this repository.

## Contents

| Path | Content |
|---|---|
| [`paper/`](paper/) | The paper, pdfLaTeX source, with a Japanese translation in `paper/ja/`. `make public` builds it ([paper/README.md](paper/README.md)) |
| [`verify/`](verify/) | The verification kit: extremality, distinctness of the fingerprints, the generators of the automorphism groups with a lower bound for the orders from orbits, and the sum of 1/\|Aut L\| against King's mass ([verify/README.md](verify/README.md)) |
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

The kit does not prove the exact orders \|Aut L\|, on which the sum of check 4 depends. For the 143,316 lattices with
2 < \|Aut L\| ≤ 10⁶ it shows that the group is at least as large as stated. That all orders are exact comes from Theorem 1.2 of the
paper and from a comparison of the rows with that classification, which was made outside the kit. King's mass is taken from his
paper and not computed again. [verify/README.md](verify/README.md#the-four-checks) explains this under “Why they suffice”.

To find a lattice of your own in the list, give any Gram matrix of it to `verify/identify.py`
([verify/README.md](verify/README.md#looking-up-a-lattice)) and paste the line that it prints at
<https://math.roiban1344.com/extremal32/identify>.

## Licenses

Programs are under the Apache License 2.0 ([LICENSE](LICENSE)); data, results and text, including the paper, are under
CC BY 4.0 ([LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)). [LICENSES.md](LICENSES.md) says which applies to which file.
The icons of the site, except its own mark, are by other projects (Lucide, Feather, Octicons); their licenses are at the top of [`site/icons.svg`](site/icons.svg).

## Citing

If you use the list or a lattice in it, please cite the Zenodo record of the list. If you use a theorem or a method, cite the paper.

- The list: *The extremal even unimodular lattices of dimension 32*, version 1, Zenodo, 2026,
  <https://doi.org/10.5281/zenodo.25716020>. The record names the author.
- The paper: *Classification of the extremal even unimodular lattices of dimension 32*, 2026,
  [hexagon:2612.11235](https://hexagonmath.org/2612.11235)

[CITATION.cff](CITATION.cff) has the same two entries: the list as the main one, the paper under `references`.

## Japanese version

[README.ja.md](README.ja.md) is a direct translation of this file. When one of the two is changed, the other is changed
in the same commit.

## Earlier version

An earlier, partial version of this work is in
[rank-32-extremal-even-unimodular-lattices](https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices),
which is kept as it was and archived.
