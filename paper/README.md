# The paper: Classification of the extremal even unimodular lattices of dimension 32

pdfLaTeX source of the new paper (decision K23 of the publication plan: the first paper, on the number of
classes and the lattices with automorphisms other than ±1, and the second paper, on their automorphism
groups, are merged into one paper; title K26; lattices of particular interest in an appendix, K25).
Hexagon accepts pdfLaTeX sources only, so nothing here may need LuaLaTeX, XeLaTeX, biber or shell escape.

## Build

```sh
cd paper
make            # = pdflatex main.tex twice; the final text, author roiban1344 (set \drafttrue in preamble.tex to show notes)
make public     # final version, author roiban1344 -> main-public.pdf
make submission # final version with the author's name and ORCID -> main-submission.pdf
```

`make` and `make public` give the same text; `make submission` differs only in the author block. `make submission` reads the
author block from `author-submission.tex`, which is not kept in the repository: copy
`author-submission.example.tex` and fill it in. The final versions stop with an error while a `\todo` is open.

`make hexagon DATE="December 29, 2026"` makes `hexagon.zip`, the source of the submitted version for Hexagon. Hexagon
publishes the source and compiles `main.tex` without options, so `tools/make_hexagon_zip.py` includes only the files that
are read, removes the comments and the hidden notes, and selects the final version in `main.tex` itself. It then compiles
the ZIP in an empty directory and checks that the text of the PDF is the same as that of this directory. The ZIP contains
the author's name, so it is not kept in the repository.

Needs a standard TeX Live (amsart, lmodern, amsmath, mathtools, booktabs, longtable, enumitem,
newunicodechar, tikz, hyperref).

## Layout

| Path | Content |
|---|---|
| `main.tex` | Title, abstract, order of the sections |
| `preamble.tex` | Packages, theorem environments, macros. The provisional names of the parts of the classification (`\Sgen`, `\SCC`, `\SCQ`) and of the method (`\methodname`) are defined here only, so that decisions J8, J18 and J19 change one line each |
| `sections/` | The sections of the paper, in order, and the parts that they `\input` (for example `02a-lattices`, `app-count-proof`, `app-notable-gluings`); names say what a file contains |
| `legacy/` | Not part of the paper: title blocks, introductions and reference lists of the two earlier papers, kept as a record of the migration |
| `references.tex` | The bibliography: the two earlier reference lists merged, with their alphabetic labels |

The text of the two earlier papers that the paper uses was migrated from Typst into `legacy/` and has since been
moved to `sections/` under names that say what it contains (the old names are listed in `RENAME` of
`tools/make_hexagon_zip.py` at commit `638dfff`). Only the record files `p1-00`, `p1-01`, `p1-12`, `p2-00`, `p2-01`, `p2-11`, `refs-p1` and `refs-p2` stay in `legacy/`.

## Draft marks

`\todo{...}` marks an open place, the `draftnote` environment a note on what is to be done, and
`\migrationtodo{...}` a place the converter could not translate (none are left in the text that is
input). The boxes headed "What this section does" of the earlier papers are kept as `sectionnote`. All of
these are shown while `\drafttrue` is set in `preamble.tex`; `\draftfalse`, the default, hides the notes and the
section notes.

## Where the text came from

`legacy/` was produced by `tools/typ2tex/typ2tex.py` from the Typst sources in the lab repository
(`heritage/studies/rank32/paper/` at commit `42e9cdf`), which are the latest version of the two papers,
and then edited by hand: sections demoted to subsections where they now sit inside a section of the new
paper, the release-specific paragraphs of §7.4 of the first paper replaced by notes, the figure of
Theorem 5.1 of the second paper redrawn in TikZ, and a few symbols fixed. Then `tools/typ2tex/renumber.py` replaced
the fixed numbers of the earlier papers by labels and references (labels `p1:sec:4.1.3`, `p1:tab:7`,
`p1:Lemma:2.1`, `p1:eq:4.1`, and the same with `p2:`), so the text follows the new numbering. The
counts that depended on a threshold or on the literature read have been removed, and "rank 32" reads
"dimension 32". The rest of the revision is plan task P3.
