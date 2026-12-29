# The database site

Search and pages for all 11,044,268 lattices of the list. There is no database server: the browser searches in a few
small files, and one lattice is read from the published files `lattices-NN.jsonl.gz` themselves as a piece of 256 KiB
(`PIECE` in `search.js`).

| File | Content |
|---|---|
| `build.py` | Writes the search files from the published rows, and checks digests, labels and order on the way. Needs `numpy`. About 2 minutes on 4 cores |
| `members.py` | Writes `members.tsv` and `SHA256SUMS` from the row files. Standard library only |
| `search.js` | The data and the search, for the browser, `worker.js` and the tests. No dependencies |
| `app.js`, `style.css` | The pages; the design is described in [`DESIGN.md`](DESIGN.md) |
| `groups.json` | Facts on the automorphism groups, computed with GAP 4.16.1: center, abelianization, composition factors, O_2 and its quotient, conjugacy classes, exponent. Keys: `order,number` of the Small Groups Library, or the label in the earlier database for the groups without a number |
| `icons.svg`, `favicon.svg` | The mark of the site, and in `icons.svg` icons of Lucide (ISC License, some of them from Feather, MIT License) and the mark of GitHub from Octicons (MIT License); the license texts are at the top of `icons.svg` |
| `text.js` | The text of the pages in English and Japanese; a change of a text is made in both |
| `video-en.webp`, `video-ja.webp` | The pictures that stand for the video on the page *About* until it is played |
| `theme.js` | The choice of light, dark or system, and the place of the popovers; also used by the top page of math.roiban1344.com |
| `index.html`, `index-ja.html` | The header, the footer and the title in English and in Japanese |
| `worker.js` | The server: static files with range requests, addresses of pages, and `L/<label>.json`. A Cloudflare Worker with an R2 bucket |
| `serve.mjs` | Runs `worker.js` on local files with Node, without Cloudflare |
| `wrangler.example.jsonc` | Example settings for Cloudflare |
| `test/` | `reference.py` counts the results of 27 queries directly from the rows; `test.mjs` compares the search with them and checks labels and fingerprints; `text.mjs` checks that both languages have the same texts; `browser.cjs` opens every page |

## Running it on your computer

ROWS is a directory with 16 files of the data record,
[doi:10.5281/zenodo.25716020](https://doi.org/10.5281/zenodo.25716020) (3.2 GB):

```
ROWS/lattices-00.jsonl.gz … ROWS/lattices-13.jsonl.gz    the rows
ROWS/members.tsv                                         where the gzip members of 64 rows are
ROWS/SHA256SUMS                                          digests of the other files
```

[`../data/README.md`](../data/README.md) gives the format of each. If you have only the row files, `python3 members.py
ROWS` makes `members.tsv` and `SHA256SUMS`, or compares them if they exist. The site needs the whole list: the 34 rows
of `../data/sample/` do not work, because the last number of the labels must count up without gaps.

```sh
python3 build.py ROWS SEARCH_FILES
node serve.mjs SEARCH_FILES ROWS          # http://localhost:8032/extremal32/

python3 test/reference.py ROWS SEARCH_FILES > counts.json   # about 4 minutes on 4 cores
node test/test.mjs SEARCH_FILES ROWS counts.json
node test/text.mjs
node test/browser.cjs                     # with serve.mjs running; needs playwright
```

## What the browser loads

| Action | Loaded |
|---|---|
| Opening the search page; search by \|Aut L\| or k_max | about 0.1 MB, without fonts |
| Opening a lattice | 0.5 MB: one piece of 256 KiB of `members.bin` and one of `lattices-NN.jsonl.gz` (see below) |
| Search by the group, its elements or the 2-rank | 0.36 MB |
| Search by a_k | the values of a_k for each k_max that the other conditions allow: a_9 14.2 MB for all, 2.3 MB for k_max = 12; a_10 7.5 MB; a_11 to a_16 0.9 MB together |

To open a lattice, the browser first reads in `members.bin` where the gzip member with its 64 rows begins and ends, then reads
that member, which has about 20 KB. Both are cut out of whole pieces of 256 KiB, the unit in which the static files are stored.
For the first lattice these are `members.bin/0.bin` and `lattices-00.jsonl.gz/0.bin`, 524,288 bytes for a member of 18,466
bytes. A member that crosses the border of two pieces needs both. A piece in the cache of the browser is not loaded again, and
compression by the server can make the transfer smaller. The first lattice with Aut L ≠ {±1} also needs `groups.json`.

`lattices.csv.gz` (112 MB) is for download only: the invariants of every lattice without Gram matrices.

## Addresses

| Address | Content |
|---|---|
| `/extremal32/?k_max=13&a12=60-&aut=2` | A search. A range is `from-to`; either end can be left out |
| `/extremal32/L/<label>` | A lattice; a label `32.<\|Aut L\|>.<i>` of the earlier database leads to the same page |
| `/extremal32/L/<number>` | The lattice with this number, 1 to 11,044,268; leads to the address with its label |
| `/extremal32/L/<label>.json`, `L/<number>.json` | Its row, byte for byte as in the published file |
| `/extremal32/F/<fingerprint>` | The lattice with this fingerprint; leads to the address with its label, the canonical one (`rel="canonical"`) |
| `/extremal32/ja/…` | The same pages in Japanese, with the same parameters |
| `/extremal32/data/<version>/<file>` | The published files and the search files, with range requests |
| `/extremal32/files/<version>/<file>` | The search files, for the pages; `<file>/<i>.bin` is piece `i` of a file that is read in parts |

Parameters of a search: `aut`, `trivial` (1: Aut L = {±1}, 0: other), `prime` (repeatable), `two_group` (1 or 0),
`has` (`odd-prime`, `involution`, `square-minus-1`; repeatable), `two_rank`, `group` (`Q8` or `[96,3]`), `k_max`,
`a9` to `a32`, `literature=1`, `order=desc`, `page`. All conditions must hold.

## Putting it on Cloudflare

Upload `index.html`, `index-ja.html`, `app.js`, `search.js`, `text.js`, `theme.js`, `style.css`, `icons.svg`, `favicon.svg`, `groups.json`, `video-en.webp` and `video-ja.webp` under the prefix `PAGES`, and the search files and
`lattices-NN.jsonl.gz` under `DATA` + `VERSION` + `/`. The version is also in `data-version` of `index.html` and `index-ja.html` (`local`
in the source), so that a new version of the data gets new addresses. No file exceeds 250 MB.

All addresses except `data/` and `<label>.json` can also be static files, without a Worker: the pages, the search files, and the
files that are read in parts (`lattices-NN.jsonl.gz`, `members.bin`, `fp-index.bin`, `fp.bin`) cut into pieces, 12,942 files in all.

A site at another address than `/extremal32/` needs `BASE` in the settings and `<base>` in `index.html` and `index-ja.html` changed.
