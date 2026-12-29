# The paper: Classification of the extremal even unimodular lattices of dimension 32

pdfLaTeX source of the paper. It merges two earlier papers, one on the number of classes and the lattices with
automorphisms other than ±1 and one on their automorphism groups, and puts the lattices of particular interest in an
appendix. Hexagon accepts pdfLaTeX sources only, so nothing here may need LuaLaTeX, XeLaTeX, biber or shell escape.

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
| `preamble.tex` | Packages, theorem environments, macros. The name of the method (`\methodname`) is defined here only |
| `sections/` | The sections of the paper, in order, and the parts that they `\input` (for example `02a-lattices`, `app-count-proof`, `app-notable-gluings`); names say what a file contains |
| `references.tex` | The bibliography: the two earlier reference lists merged, with their alphabetic labels |

## Draft marks

`\todo{...}` marks an open place, the `draftnote` environment a note on what is to be done, and
`\migrationtodo{...}` a place left over from the conversion of the earlier papers (none are left). The boxes headed "What this section does" of the earlier papers are kept as `sectionnote`. All of
these are shown while `\drafttrue` is set in `preamble.tex`; `\draftfalse`, the default, hides the notes and the
section notes.

## Where the text came from

The text of the two earlier papers was converted from Typst to LaTeX and then edited by hand: sections moved inside the
sections of the new paper, the figure of the automorphism groups redrawn in TikZ, and the fixed numbers of the earlier
papers replaced by labels (`p1:sec:4.1.3`, `p1:tab:7`, `p2:...`), so that the text follows the new numbering. Counts
that depended on a threshold have been removed, and "rank 32" reads "dimension 32".
