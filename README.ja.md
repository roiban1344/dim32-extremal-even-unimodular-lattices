# 32次元の極値偶ユニモジュラー格子の分類

[English](README.md)

32次元の極値偶ユニモジュラー格子、すなわちノルム2のベクトルを持たない32次元の偶ユニモジュラー格子の同型類は、ちょうど
**11,044,268** 個ある。このリポジトリには、それを証明する論文、一覧を作ったプログラムを使わずに一覧を検査する検証キット、
データの形式、文献との照合、Lean 4 による部分的な形式化、探索のプログラム、計算記録、データベースのサイトのソースがある。

| | |
|---|---|
| データベース（検索と格子ごとのページ） | <https://math.roiban1344.com/extremal32/ja/> |
| 一覧と検証キット（Zenodo） | <https://doi.org/10.5281/zenodo.25716020> |
| 計算記録と探索のプログラム（Zenodo） | <https://doi.org/10.5281/zenodo.25716515> |

一覧そのもの（14ファイル、3.1 GB）は Zenodo にあり、このリポジトリには入っていない。

## 内容

| パス | 内容 |
|---|---|
| [`paper/`](paper/) | 論文の pdfLaTeX ソース。日本語訳は `paper/ja/`。`make public` でビルドする（[paper/README.md](paper/README.md)） |
| [`verify/`](verify/) | 検証キット：極値性、指紋の相異、自己同型群の位数、King の質量（[verify/README.md](verify/README.md)） |
| [`data/`](data/) | 1行の形式、JSON Schema、34行の標本、読み込みの例（[data/README.md](data/README.md)） |
| [`literature/`](literature/) | 文献に名前の出てくる32次元の格子と、一覧での位置 |
| [`lean/`](lean/) | 証明の一部の Lean 4 による形式化と、行の検査器 |
| [`code/`](code/) | 探索のプログラム（frame–glue enumeration）。数分で動く小さな例つき（[code/README.md](code/README.md)） |
| [`record/`](record/) | 計算記録：方法、規模、行った検査 |
| [`site/`](site/) | データベースのサイトのソース |

各ディレクトリの README は英語。

## 一覧の検査

```sh
cc -O3 -march=native -fopenmp -o frames verify/frames.c -lm
cc -O3 -march=native -o extremal verify/extremal.c -lm

# このリポジトリの標本（34行、4コアで約7分）
python3 verify/kit.py --partial --frames ./frames --recompute all --threads 4 \
    data/sample/lattices.jsonl > out.txt
diff out.txt verify/expected/sample.txt

# Zenodo の全行：4つの検査と、無作為に選んだ100行のフレームの分布の再計算
python3 verify/kit.py --fast ./extremal --frames ./frames --recompute 100 --threads 4 lattices*.jsonl.gz
```

手元の格子が一覧のどれかを調べるには、その格子の任意の Gram 行列を `verify/identify.py` に渡す
（[verify/README.md](verify/README.md#looking-up-a-lattice)）。

## ライセンス

プログラムは Apache License 2.0（[LICENSE](LICENSE)）、データ・結果・論文を含む文章は CC BY 4.0
（[LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)）。どのファイルにどちらが付くかは [LICENSES.md](LICENSES.md) にある。

## 引用

論文と、一覧の Zenodo の記録 <https://doi.org/10.5281/zenodo.25716020> を引用してほしい。詳細は [CITATION.cff](CITATION.cff) にある。

## 日本語版について

このファイルは [README.md](README.md) の直訳である。片方を変えるときは、同じコミットでもう片方も変える。

## 以前のバージョン

この研究の以前の、部分的なバージョンは
[rank-32-extremal-even-unimodular-lattices](https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices)
にあり、そのまま残してアーカイブしている。
