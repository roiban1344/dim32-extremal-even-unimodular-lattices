# 32次元の極値偶ユニモジュラー格子の分類

[English](README.md)

32次元の極値偶ユニモジュラー格子、すなわちノルム2のベクトルを持たない32次元の偶ユニモジュラー格子の同型類は、ちょうど
**11,044,268** 個ある。このリポジトリには、それを証明する論文、一覧を作ったプログラムを使わずに一覧を検査する検証キット、
データの形式、文献との照合、Lean 4 による部分的な形式化、探索のプログラム、計算記録、データベースのサイトのソースがある。

| | |
|---|---|
| データベース（検索と格子ごとのページ） | <https://math.roiban1344.com/extremal32/ja/> |
| 論文（Hexagon） | [hexagon:2612.11235](https://hexagonmath.org/2612.11235) |
| 論文の PDF（英語版と日本語訳） | [リリース v2026-12-29](https://github.com/roiban1344/dim32-extremal-even-unimodular-lattices/releases/tag/v2026-12-29) |
| 一覧と検証キット（Zenodo） | <https://doi.org/10.5281/zenodo.25716020> |
| 計算記録と探索のプログラム（Zenodo） | <https://doi.org/10.5281/zenodo.25716515> |
| 論文の解説動画（YouTube、28分。英語版は <https://youtu.be/LCGTOqqLnXg>） | <https://youtu.be/0HsS9OmGbMU> |

一覧そのもの（14ファイル、3.2 GB）は Zenodo にあり、このリポジトリには入っていない。

## 内容

| パス | 内容 |
|---|---|
| [`paper/`](paper/) | 論文の pdfLaTeX ソース。日本語訳は `paper/ja/`。`make public` でビルドする（[paper/README.md](paper/README.md)） |
| [`verify/`](verify/) | 検証キット：極値性、指紋の相異、自己同型群の生成元と軌道による位数の下界、1/\|Aut L\| の和と King の質量の一致（[verify/README.md](verify/README.md)） |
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

検査4の和は位数 \|Aut L\| の正確な値に依存するが、このキットは正確な位数までは証明しない。2 < \|Aut L\| ≤ 10⁶ の 143,316 個の格子に
ついて、群の位数が記載の値以上であることを示す。すべての位数が正確であることの根拠は、論文の定理1.2と、キットの外で行った、各行と
分類結果との照合である。King の質量は King の論文の値を使い、再計算はしない。詳細は
[verify/README.md](verify/README.md#the-four-checks) の “Why they suffice” にある。

手元の格子が一覧のどれかを調べるには、その格子の任意の Gram 行列を `verify/identify.py` に渡し
（[verify/README.md](verify/README.md#looking-up-a-lattice)）、出力の行を <https://math.roiban1344.com/extremal32/ja/identify> に貼り付ける。

## ライセンス

プログラムは Apache License 2.0（[LICENSE](LICENSE)）、データ・結果・論文を含む文章は CC BY 4.0
（[LICENSE-CC-BY-4.0.txt](LICENSE-CC-BY-4.0.txt)）。どのファイルにどちらが付くかは [LICENSES.md](LICENSES.md) にある。
サイトのアイコンは、サイト自体のマークを除き、他のプロジェクト（Lucide、Feather、Octicons）のもので、ライセンスは [`site/icons.svg`](site/icons.svg) の冒頭にある。

## 引用

一覧や個々の格子を利用した場合は一覧の Zenodo の記録を、定理や手法を利用した場合は論文を引用してほしい。

- 一覧：*The extremal even unimodular lattices of dimension 32*, version 1, Zenodo, 2026,
  <https://doi.org/10.5281/zenodo.25716020>。著者名は Zenodo の記録にある。
- 論文：*Classification of the extremal even unimodular lattices of dimension 32*, 2026,
  [hexagon:2612.11235](https://hexagonmath.org/2612.11235)

[CITATION.cff](CITATION.cff) にも同じ2件がある（一覧が本体、論文は `references`）。

## 日本語版について

このファイルは [README.md](README.md) の直訳である。片方を変えるときは、同じコミットでもう片方も変える。

## 以前のバージョン

この研究の以前の、部分的なバージョンは
[rank-32-extremal-even-unimodular-lattices](https://github.com/roiban1344/rank-32-extremal-even-unimodular-lattices)
にあり、そのまま残してアーカイブしている。
