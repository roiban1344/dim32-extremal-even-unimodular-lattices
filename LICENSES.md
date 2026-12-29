# Licenses

The license of a file depends on what the file is, not on its directory. This holds for the whole project and for every
archive that contains only a part of it.

| Kind of file | License | Text of the license |
|---|---|---|
| **Programs**: source files in Python, C, Lean, Sage, PARI/GP, Magma, JavaScript, HTML, CSS and shell, with their build and configuration files (`lakefile.toml`, `lake-manifest.json`, `lean-toolchain`, `code/completeness/final-config.json`, `code/MANIFEST.sha256`) | Apache License 2.0 | [LICENSE](LICENSE) (the same text is in `code/LICENSE` and `lean/LICENSE`) |
| **Data and results**: all other `.jsonl`, `.json`, `.csv`, `.tsv` and `.txt` files, and the published list (`lattices-*.jsonl.gz`, `members.tsv`, `SHA256SUMS`) | Creative Commons Attribution 4.0 International (CC BY 4.0) | [LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt) |
| **Text**: the paper, the computation record and the README files | CC BY 4.0 | [LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt) |

Examples: the programs in `literature/scripts/` and `data/examples/` are under the Apache License 2.0, and the tables in
`literature/` are under CC BY 4.0. In `code/`, the programs are under the Apache License 2.0; the data and results are under
CC BY 4.0, among them `cloud/largest-groups.jsonl`, `tables/classes-k12.jsonl`, `tables/classes-k13.jsonl` and
`fano-all/results.jsonl`.

`site/icons.svg` contains icons of other projects under their own licenses: Lucide (ISC License; some icons come from Feather,
MIT License) and the mark of GitHub from Octicons (MIT License). Their copyright notices and license texts are at the top of that
file. The mark of the site, which is the symbol `mark` in that file and `site/favicon.svg`, is our own and under CC BY 4.0.

Copyright 2026 roiban1344.
