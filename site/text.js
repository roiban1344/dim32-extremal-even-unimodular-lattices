// The text of the pages in English and Japanese. Both languages have the same keys (test/text.mjs); app.js holds no
// text of its own. The header, the footer and the title are in index.html and index-ja.html.

// A formula is written as m`…`: letters in italics, k_max and similar with subscripts, in the typeface for formulas.
const m = ([s]) => `<span class="m">${s.replace(/_\{?(max|kmax|k|[0-9]+)\}?/g, (_, x) => `<sub>${x === 'kmax' ? 'k<sub>max</sub>' : x}</sub>`)
  .replace(/(<\/?su[bp]>)|\bAut\b|\bmax\b|&\w+;|[A-Za-z]/g, x => /^[A-Za-z]$/.test(x) ? `<i>${x}</i>` : x)}</span>`;
const NQ = '<span class="m"><i>N</i> . <i>Q</i></span>';
export const MATH = {core: m`O_2(Aut L)`, quotient: m`Aut L / O_2(Aut L)`, k: m`k_max`, a: m`a_kmax`, aut: m`Aut L`, order: m`|Aut L|`, trivial: m`Aut L = {±1}`, nontrivial: m`Aut L ≠ {±1}`, ak: k => `<span class="m"><i>a</i><sub>${k}</sub></span>`};
const K = MATH.k, AK = MATH.a, L = m`L`, AUT = MATH.aut, ORD = MATH.order, ROW = m`(a_kmax, …, a_2)`, ORDER = m`(|Aut L|, k_max, a_kmax, …, a_2)`;
const KING = 'O. King (<i>A mass formula for unimodular lattices with no roots</i>, Math. Comp. 72 (2003) 839–863)';
const MASS = '1310037331282023326658917/238863431761920000';

const en = {
  def: { // [term, definition]; a term is marked by term(key, …) in app.js and opens its definition
    lattice: ['Extremal even unimodular lattice', `The norm of a vector ${m`v`} is the inner product ${m`(v, v)`}. A lattice is even unimodular if it is integral, all its norms are even, and its determinant is 1. In dimension 32 the smallest nonzero norm of such a lattice is 2 or 4; the lattice is extremal if it is 4.`],
    aut: ['Automorphism group', `${AUT} is the group of all isometries of ${L} onto itself. It always contains ${m`−1`}, so its order ${ORD} is even.`],
    frame: ['Frame', `Two vectors of norm 8 in the same coset of ${m`2L`} in ${L} are equal, opposite or orthogonal. If a coset contains exactly ${m`k`} pairs ${m`±v`} of vectors of norm 8, with ${m`k ≥ 1`}, these ${m`k`} mutually orthogonal pairs are a frame of size ${m`k`}.`],
    dist: ['Frame distribution', `The numbers ${m`a_1, a_2, a_3, …`}, where ${m`a_k`} is the number of frames of size ${m`k`} of ${L}. A frame of size ${m`k`} is the set of all ${m`k`} pairs ${m`±v`} of vectors of norm 8 in one coset of ${m`2L`} in ${L}. Two lattices of this database are isometric exactly when their frame distributions agree.`],
    kmax: ['Size of the largest frames', `${K} is the largest size of a frame of ${L}: the largest ${m`k`} with ${m`a_k &gt; 0`}. A frame of size ${m`k`} is the set of all ${m`k`} pairs ${m`±v`} of vectors of norm 8 in one coset of ${m`2L`} in ${L}.`],
    akmax: ['Number of the largest frames', `${AK} is the number of frames of ${L} of the largest size ${K}, that is, the last nonzero number of the frame distribution. A frame of size ${m`k`} is the set of all ${m`k`} pairs ${m`±v`} of vectors of norm 8 in one coset of ${m`2L`} in ${L}.`],
    label: ['Label', `A label has the form 32.${ORD}.${K}.${AK}.${m`i`}: the dimension, the order of the automorphism group, the size and the number of the largest frames, and a number ${m`i`}. It counts the lattices that share the first four fields, in the lexicographic order of ${ROW}, smaller first.`],
    number: ['Number', `The position of the lattice in the whole list, counted from 1. The lattices are ordered by ${ORDER}: these integers are compared as numbers, from left to right, smaller first. This is the order of the labels. No two lattices agree in all of them, so the number is determined by the isometry class.`],
    fp: ['Fingerprint', `The first 32 hexadecimal digits of the SHA-256 of a fixed text form of ${m`(a_2, a_3, …)`}: a short form of the frame distribution.`],
    rank: ['2-rank', `The largest ${m`r`} such that ${AUT} contains a subgroup isomorphic to <span class="m">(<i>C</i><sub>2</sub>)<sup><i>r</i></sup></span>.`],
    gram: ['Gram matrix', `The matrix of the inner products of a basis of ${L}. The basis is LLL-reduced. The matrix is not canonical: other Gram matrices of the same lattice exist.`],
    group: ['Names of groups', `The names are those of the function StructureDescription of GAP, for example C2 x C2, D8 or Q8 (D8 has order 8). [96,3] is the group with this number in the Small Groups Library of GAP: order 96, number 3. For the largest groups the form ${NQ} is used instead: a group with a normal subgroup ${m`N`} and the quotient ${m`Q`}, where the extension may or may not split. A name does not determine the group: two groups with the same name need not be isomorphic, but groups with the same number are. In it, 2<sup>n</sup> is the elementary abelian group of this order, [2<sup>n</sup>] a 2-group of this order whose structure is not specified, 2<sup>1+2n</sup><sub>+</sub> the extraspecial group of type +, and ∘ the central product.`],
    sgl: ['Small Groups Library', 'A catalog of finite groups of small order up to isomorphism, by H. U. Besche, B. Eick and E. A. O’Brien, included in GAP and Magma. It contains, among others, all groups of order at most 2000 except 1024. [96,3] is group number 3 of order 96; in GAP it is SmallGroup(96,3).'],
    abel: ['Abelianization', `The quotient of ${AUT} by its commutator subgroup, that is, the largest abelian quotient. C2<sup>3</sup> stands for C2 × C2 × C2.`],
    factors: ['Composition factors', `The simple quotients of successive terms in a composition series of ${AUT}. The number in parentheses is the multiplicity. PSL, PSU and Ω<sup>+</sup> are the simple groups of linear, unitary and orthogonal type; A5 and A6 are alternating groups.`],
    core: ['Largest normal 2-subgroup', `${MATH.core} is the largest normal subgroup of ${AUT} whose order is a power of 2. It contains ${m`−1`}. Its nilpotency class is the length of its lower central series.`],
    exponent: ['Exponent', `The least common multiple of the orders of all elements of ${AUT}.`],
  },

  noRank: ' It is not yet computed for some lattices with large groups; a search by 2-rank omits these.',
  source: {
    'frame-13': 'gluing of a frame of 13 pairs and its orthogonal complement', 'frame-12': 'gluing of a frame of 12 pairs and its orthogonal complement',
    'walk': 'random walk on 2-neighbours', 'cleanup': 'random walk on 2-neighbours, after the enumeration by frames', 'database-v2': `classification of the lattices with ${MATH.nontrivial}`,
  },
  error: 'Error: ', page: {tables: 'Tables', identify: 'Identify', data: 'Data', about: 'About'},

  conditions: 'Conditions', from: 'from', to: 'to', any: 'any', apply: n => `Show ${n} results`, notNumber: 'Enter a whole number.',
  form: { // labels of the form
    order: `Order ${ORD}`, group: 'Group', groupHint: 'C2 x C2 or [96,3]', primes: `Prime divisors of ${ORD}`, trivial: 'Type', two: '2-group', rank: '2-rank', has: 'Contains',
    frames: 'Frames', number: `Number ${m`a_k`} of frames of size ${m`k`}`, addSize: 'Another size', other: 'Literature', literature: 'Occurs in the literature',
  },
  isTwo: '2-group', notTwo: 'Not a 2-group',
  has: {'odd-prime': 'an element of odd prime order', 'involution': `an involution ≠ ${m`−1`}`, 'square-minus-1': `${m`g`} with ${m`g² = −1`}`},
  chip: { // a condition in force
    group: name => `group name ${name}`,
    prime: p => `${p} divides ${ORD}`, two: yes => yes ? '2-group' : 'not a 2-group', rank: r => `2-rank ${r}`, literature: 'occurs in the literature',
  },
  sameGroup: 'Lattices with this group', sameName: 'Lattices with this group name', again: 'Try again',

  search: 'Search', home: 'Database of the extremal even unimodular lattices of dimension 32',
  searchIntro: (n, term) => `The complete list of the ${term('extremal even unimodular lattices')} of dimension 32: ${n} isometry classes. Each lattice has its Gram matrix, its automorphism group and its ${term('frame distribution', 'dist')}, an invariant that distinguishes all lattices of the list.`,
  openLabel: 'Open a lattice', goHint: 'Label, number, name or fingerprint', go: 'Open', goNone: 'No lattice has this label, number, name or fingerprint.', several: n => `${n} lattices have this name in the literature:`, name: 'Name', example: kind => `${kind}, e.g.`,
  ways: 'Other ways into the list', way: {identify: ['Identify a lattice', 'Find your own Gram matrix in the list'], tables: ['Tables', `Numbers of lattices by ${ORD} and ${K}`], data: ['Download the data', 'All Gram matrices, or a table of the invariants'], video: ['Video', 'The classification and its proof, and how to use this site']},
  results: n => `${n} lattices`, csv: 'CSV', csvTitle: 'Download the table of all results as CSV', csvNote: data => `The CSV has the columns of the table for all results, with all names and references of each lattice. The Gram matrices of the whole list are under ${data}.`, columns: 'Columns',
  removeFilter: 'Remove condition', clear: 'Clear all',
  loading: (all, got) => got ? `Loading ${got} of ${all}…` : `Loading ${all}…`,
  range: (from, to, n) => `${from}–${to} of ${n}`, noResults: 'No lattice meets all conditions.', noResultsHint: 'Remove a condition or widen a range.', label: 'Label', reverse: 'Reverse the order of the labels', nameOrRef: 'Name or reference',
  first: 'First', previous: 'Previous', next: 'Next', last: 'Last',

  notFound: 'Lattice not found', notFoundText: t => `No lattice has the label, number or fingerprint ${t}.`, backToResults: 'Search results',
  invariants: 'Invariants', common: 'Common to all lattices of the list', commonText: 'dimension 32, determinant 1, minimum norm 4, kissing number 146,880',
  autOrder: 'Order', structure: 'Group', onThisPage: 'On this page', copyLabel: 'Copy label', cite: 'How to cite',
  notComputed: 'not yet computed', elements: 'Contains',
  groupKind: 'Type', kind: {abelian: 'abelian', two: c => `2-group, not abelian, nilpotency class ${c}`, nilpotent: 'nilpotent, not abelian', solvable: 'solvable, not nilpotent', insoluble: 'not solvable', perfect: 'perfect, not solvable'},
  center: 'Center', trivialGroup: 'trivial', coreText: (n, c, z) => `order ${n}, nilpotency class ${c}, center ${z}`, classes: 'Conjugacy classes',
  format: 'Format', plain: 'Text', jsonRow: 'Row of the data file (JSON)', copy: 'Copy', copied: 'Copied', copyFailed: 'Copy failed', frameNote: `Number ${m`a_k`} of frames of each size ${m`k`}, up to the largest size ${K}.`, copyAll: 'Copy as a list', jsonFile: 'JSON file',
  generators: 'Generators of the automorphism group', generatorsNote: `Integer matrices ${m`g`} with ${m`gᵀGg = G`}, where ${m`G`} is the Gram matrix above; they act on columns.`,
  toggle: (open, n) => `${open ? 'Hide' : 'Show'} ${n} generator${n > 1 ? 's' : ''}`,
  literature: 'Literature', samePages: l => `Other pages of the same lattice: ${l}`, sourceTitle: 'Source', computation: 'Computation',

  tablesIntro: 'Each number opens the list of these lattices.', byK: `By the size ${K} of the largest frames`, byAut: `By the order ${ORD} of the automorphism group`, lattices: 'Lattices',

  identifyTitle: 'Identify a lattice', identifyIntro: term => `Which lattice of the list is isometric to yours? The ${term('frame distribution', 'dist')} decides it: two lattices of the database are isometric exactly when their frame distributions agree. It is computed from a Gram matrix on your computer, and looked up here.`,
  step1: 'Compute the fingerprint from the Gram matrix', step1Text: (kit, doi) => `The program <code>identify.py</code> of the ${kit} (also part of the data set, ${doi}) computes the fingerprint and the frame distribution from any Gram matrix, in about two minutes. Any basis will do. It needs Python 3.8 or later and NumPy (<code>pip install numpy</code>). A faster version in C is described in the README of the kit.`,
  gramFile: lattice => `The file <code>gram.txt</code> has the 1,024 entries of the matrix, row by row. Brackets and commas are ignored, so the output of Sage, Magma or PARI/GP can be used. For an example, open ${lattice} and copy its Gram matrix as text.`,
  outputLine: 'It prints one line for each matrix: the fingerprint, then the frame distribution in brackets. Copy the whole line. For the example it begins and ends like this:',
  kit: 'verification kit', anyLattice: 'the page of a lattice',
  step2: 'Look it up', identifyHint: 'Output of identify.py, fingerprint or frame distribution', identifyHelp: `Paste the line that <code>identify.py</code> printed, or only one of its two parts. The fingerprint has 32 hexadecimal digits. A frame distribution is entered as ${m`a_1, a_2, …, a_kmax`}: integers separated by commas or spaces, zeros included, with or without [ ].`, fill: 'Fill in an example', exampleFailed: 'The example could not be loaded. Check the connection and try again.', found: 'Your lattice is',
  badInput: 'Not a frame distribution: enter at most 32 integers ≥ 0 separated by commas or spaces, 32 hexadecimal digits, or one line printed by identify.py.',
  mismatch: 'The fingerprint and the frame distribution of this line do not belong together. Copy the line again.',
  notFrame: (got, want) => `Not a frame distribution: ${m`Σ k·a_k`} is ${got}, but must be ${want}.`, noFingerprint: t => `No lattice has the fingerprint ${t}.`,

  dataIntro: (doi, license) => `The site reads the published files directly. Each line is one lattice in JSON, in the order of the labels. The same files are on Zenodo, with programs that verify the list: ${doi}. License: ${license}.`,
  choose: 'Which file to use', choice: {whole: 'All lattices with Gram matrices', table: 'Invariants of all lattices, for example for statistics', one: 'A few lattices, from a program'}, choiceOne: 'JSON, one address per lattice', parts: (n, gb) => `${n} files, ${gb} GB`,
  complete: 'Complete list with Gram matrices', completeText: (files, rows, gb) => `The ${files} files together are the list of all ${rows} lattices: ${gb} GB, one JSON object per line, compressed with gzip. The lattices are in the order of their labels: the numbers in the label are compared from left to right, smaller first. Each file can be read alone.`,
  mirror: doi => `If a download from this site fails, the same files are on Zenodo: ${doi}.`,
  fetchAll: 'Download all files', fetchAllText: files => `These commands fetch the ${files} files into the current directory and compare the SHA-256 digests. On macOS, write <code>shasum -a 256 -c</code> for <code>sha256sum -c</code>.`,
  file: 'File', labels: 'First and last label', size: 'Size', allTable: 'Table of all lattices',
  allTableText: (file, size, sha) => `${file} (${size}): label, number, ${ORD}, 2-rank, ${K} and ${m`a_9, …, a_32`} of every lattice, without Gram matrices. SHA-256: ${sha}`,
  byProgram: 'One lattice by program', byProgramText: 'The address of a lattice with <code>.json</code> at the end gives its line of the file. The number can stand in place of the label, for example <code>L/1000000.json</code>.', fields: 'Fields',
  field: { // the definitions of label and fingerprint are added in app.js
    aut_order: `${ORD}. It exceeds 2<sup>53</sup> for one lattice: read it as an exact integer.`,
    two_rank: some => `2-rank of ${AUT}${some ? '; absent if not yet computed' : ''}.`,
    element_types: `Which of these ${AUT} contains: an element of odd prime order, an involution other than ${m`−1`}, an element ${m`g`} with ${m`g² = −1`}.`,
    a: `Frame distribution ${m`a_1, …, a_kmax`}.`,
    source: list => `The computation that the Gram matrix comes from: the first of ${list} that found the lattice. It does not say which computation found it first.`,
    names: 'Names used without a reference, such as BW32.',
    literature: 'Where the lattice occurs in the literature: a key of the source and the object as named there.',
    gram_lower: 'Lower triangle of the Gram matrix, row by row (528 integers).',
    nontrivial: `Only if ${MATH.nontrivial}: Small Groups number and name of the group, where available, generators as 32 × 32 matrices.`,
    label_v2: url => `(deprecated) Only if ${MATH.nontrivial}: label in the database of the <a href="${url}">earlier repository</a>, version 2 (<code>database-v2</code>). “v2” is the version of that database; the current label is in the field <code>label</code>.`,
  },

  video: {name: 'Video', id: 'LCGTOqqLnXg', title: 'Classifying the 11,044,268 extremal even unimodular lattices in dimension 32', play: 'Play the video',
    text: 'The video explains the paper that proves the classification: why the list of 11,044,268 isometry classes is complete, how they were found, and what the finished list shows. It starts from the definition of a lattice and the Niemeier lattices in dimension 24, and ends with a tour of this site. Linear algebra and the basics of groups are enough to follow the main line. 28 minutes, in English.',
    watch: 'Watch on YouTube', other: ['Japanese version', '0HsS9OmGbMU', 'ja'], chapters: 'Chapters', list: [[0, 'Introduction'], [31, 'Lattices and the main theorem'], [384, 'Completeness by mass'], [512, 'Frames and fingerprints'], [620, `Classification of the lattices with ${m`Aut L ≠ {±1}`}`], [839, `Enumeration of the lattices with ${m`Aut L = {±1}`}`], [1055, 'Completing the proof'], [1104, 'Results'], [1268, 'Data and checks'], [1387, 'How to use this site']]},
  content: 'Content', contentText: n => `The database has one entry for each isometry class of even unimodular lattices of dimension 32 without vectors of norm 2: ${n} entries.`,
  completeness: 'Completeness', completenessText: `The entries are pairwise not isometric, because their frame distributions differ. The sum of ${m`1/|Aut L|`} over the entries equals the mass of these lattices, ${MASS}, computed by ${KING}. The orders ${ORD} rest on the classification of the lattices with ${MATH.nontrivial}.`,
  definitions: 'Definitions', citation: 'Citation', citationText: label => `If you use the list or a lattice in it, please cite the data set, and give the label of the lattice, for example ${label}. If you use a theorem or a method, cite the paper. The Zenodo records name the author.`,
  paper: 'Paper', paperPdf: 'PDF in English and Japanese', paperSource: 'TeX source', dataSet: 'Data set', computations: 'Computations', version: 'version 1', code: 'Source code', codeText: repo => `The programs, the paper source and the Lean proofs are at ${repo}.`,
};

const ja = {
  def: {
    lattice: ['極値偶ユニモジュラー格子', `ベクトル ${m`v`} のノルムとは、内積 ${m`(v, v)`} のこと。整数格子のうち、すべてのノルムが偶数で行列式が 1 のものを偶ユニモジュラー格子という。32次元では、0 でないベクトルのノルムの最小値は 2 か 4 で、4 のものを極値的という。`],
    aut: ['自己同型群', `${AUT} は、${L} から ${L} 自身への等長写像全体の群。常に ${m`−1`} を含むため、位数 ${ORD} は偶数。`],
    frame: ['フレーム', `${m`L/2L`} の同じ剰余類に属するノルム 8 の2つのベクトルは、等しいか、符号だけが異なるか、直交する。剰余類がノルム 8 のベクトルの組 ${m`±v`} をちょうど ${m`k`} 個（${m`k ≥ 1`}）含むとき、互いに直交するこの ${m`k`} 組を、大きさ ${m`k`} のフレームという。`],
    dist: ['フレームの分布', `数列 ${m`a_1, a_2, a_3, …`} のこと。${m`a_k`} は ${L} の大きさ ${m`k`} のフレームの個数。大きさ ${m`k`} のフレームとは、${m`L/2L`} の1つの剰余類に含まれるノルム 8 のベクトルの組 ${m`±v`} の全体（${m`k`} 組）をいう。このデータベースの2つの格子が同型であるのは、フレームの分布が一致するとき、かつそのときに限る。`],
    kmax: ['最大フレームの大きさ', `${K} は、${L} のフレームの大きさの最大値。つまり ${m`a_k &gt; 0`} となる最大の ${m`k`}。大きさ ${m`k`} のフレームとは、${m`L/2L`} の1つの剰余類に含まれるノルム 8 のベクトルの組 ${m`±v`} の全体（${m`k`} 組）をいう。`],
    akmax: ['最大フレームの個数', `${AK} は、${L} のフレームのうち、大きさが最大値 ${K} であるものの個数。フレームの分布 ${m`a_1, a_2, a_3, …`} の、0 でない最後の値。大きさ ${m`k`} のフレームとは、${m`L/2L`} の1つの剰余類に含まれるノルム 8 のベクトルの組 ${m`±v`} の全体（${m`k`} 組）をいう。`],
    label: ['ラベル', `32.${ORD}.${K}.${AK}.${m`i`} の形で、順に、次元、自己同型群の位数、最大フレームの大きさ、最大フレームの個数、番号 ${m`i`}。${m`i`} は、最初の4つの項目が等しい格子に、${ROW} の辞書式順序で小さいものから付ける。`],
    number: ['通し番号', `全格子の一覧の中での順番（1 から）。順序は ${ORDER} の整数を左から順に数値として比較し、小さいものが先。ラベルの順と同じ。すべての値が一致する2つの格子はないため、番号は同型類だけで決まる。`],
    fp: ['指紋', `${m`(a_2, a_3, …)`} を一定の形式の文字列で表し、その SHA-256 の先頭32桁（16進）を取ったもの。フレームの分布の短い表現。`],
    rank: ['2-階数', `${AUT} が <span class="m">(<i>C</i><sub>2</sub>)<sup><i>r</i></sup></span> と同型な部分群を含むような最大の ${m`r`}。`],
    gram: ['Gram 行列', `${L} の基底の内積を並べた行列。基底は LLL 簡約したもの。正準形ではなく、同じ格子の Gram 行列はほかにもある。`],
    group: ['群の表記', `GAP の関数 StructureDescription による名前。例：C2 x C2、D8、Q8（D8 の位数は 8）。[96,3] は、GAP の Small Groups Library で位数 96、番号 3 の群。名前だけでは群は決まらず、同じ名前の群が同型とは限らない。番号が同じ群は同型。位数が特に大きい群は ${NQ} の形で表す。正規部分群 ${m`N`} とその商群 ${m`Q`} を持つ群を意味し、拡大が分裂する場合も分裂しない場合もある。この形の中で、2<sup>n</sup> はこの位数の基本可換群、[2<sup>n</sup>] はこの位数の 2-群（構造は指定しない）、2<sup>1+2n</sup><sub>+</sub> は + 型の超特殊群、∘ は中心積を表す。`],
    sgl: ['Small Groups Library', '位数の小さい有限群を同型を除いて列挙し、番号を付けた一覧。H. U. Besche、B. Eick、E. A. O’Brien が作成し、GAP と Magma に収録。位数 1024 を除く位数 2000 以下のすべての群を含む。[96,3] は位数 96 の3番の群で、GAP では SmallGroup(96,3) で得られる。'],
    abel: ['可換化', `${AUT} の交換子部分群による商群。${AUT} の商群のうち最大の可換群。C2<sup>3</sup> は C2 × C2 × C2 を表す。`],
    factors: ['組成因子', `${AUT} の組成列で隣り合う項の商として現れる単純群。括弧内は重複度。PSL、PSU、Ω<sup>+</sup> は線型群、ユニタリ群、直交群から得られる単純群、A5 と A6 は交代群。`],
    core: ['最大の正規 2-部分群', `${MATH.core} は、${AUT} の正規部分群のうち、位数が 2 の冪である最大のもの。${m`−1`} を含む。冪零クラスは降中心列の長さ。`],
    exponent: ['指数（exponent）', `${AUT} のすべての元の位数の最小公倍数。`],
  },

  noRank: '位数の大きい群を持つ一部の格子では未計算。2-階数による検索の結果には、これらの格子を含まない。',
  source: {
    'frame-13': '大きさ 13 のフレームとその直交補空間の貼り合わせ', 'frame-12': '大きさ 12 のフレームとその直交補空間の貼り合わせ',
    'walk': '2-近傍のランダムウォーク', 'cleanup': '2-近傍のランダムウォーク（フレームによる列挙の後に実行）', 'database-v2': `${MATH.nontrivial} の格子の分類`,
  },
  error: 'エラー: ', page: {tables: '集計表', identify: '同定', data: 'データ', about: '概要'},

  conditions: '検索条件', from: '下限', to: '上限', any: '指定なし', apply: n => `${n} 件の結果を表示`, notNumber: '0以上の整数のみ',
  form: {
    order: `位数 ${ORD}`, group: '群', groupHint: 'C2 x C2、[96,3] など', primes: `${ORD} の素因数`, trivial: '種別', two: '2-群', rank: '2-階数', has: '含まれる元',
    frames: 'フレーム', number: `大きさ ${m`k`} のフレームの個数 ${m`a_k`}`, addSize: '別の大きさを追加', other: '文献', literature: '文献に記載あり',
  },
  isTwo: '2-群である', notTwo: '2-群でない',
  has: {'odd-prime': '奇素数位数の元', 'involution': `${m`−1`} 以外の対合`, 'square-minus-1': `${m`g² = −1`} となる ${m`g`}`},
  chip: {
    group: name => `群の名前 ${name}`,
    prime: p => `${ORD} の素因数 ${p}`, two: yes => yes ? '2-群である' : '2-群でない', rank: r => `2-階数 ${r}`, literature: '文献に記載あり',
  },
  sameGroup: 'この群を持つ格子', sameName: '群の名前が同じ格子', again: '再試行',

  search: '検索', home: '32次元極値<wbr>偶ユニモジュラー格子<wbr>データベース',
  searchIntro: (n, term) => `32次元の${term('極値偶ユニモジュラー格子')}の完全な一覧。全 ${n} 個の同型類の Gram 行列、自己同型群、${term('フレームの分布', 'dist')}（一覧の格子をすべて区別する不変量）を収録。`,
  openLabel: '格子のページを開く', goHint: 'ラベル、通し番号、名前、指紋', go: '開く', goNone: 'このラベル、通し番号、名前、指紋の格子はなし', several: n => `文献でこの名前を持つ格子は ${n} 個：`, name: '名前', example: kind => `${kind}の例`,
  ways: '検索以外の使い方', way: {identify: ['格子の同定', '手元の Gram 行列と同型な格子の検索'], tables: ['集計表', `${ORD} と ${K} ごとの格子の個数`], data: ['データのダウンロード', '全格子の Gram 行列、または不変量の表'], video: ['解説動画', '分類とその証明、このサイトの使い方']},
  results: n => `${n} 件`, csv: 'CSV', csvTitle: '検索結果の表をすべて CSV でダウンロード', csvNote: data => `CSV の内容は、検索結果の全件と表示中の列。名前と文献は、各格子のすべてを収録。全格子の Gram 行列は「${data}」からダウンロード可能。`, columns: '列',
  removeFilter: '条件を削除', clear: 'すべて解除',
  loading: (all, got) => got ? `読み込み中… ${got} / ${all}` : `読み込み中… ${all}`,
  range: (from, to, n) => `${n} 件中 ${from}–${to} 件`, noResults: 'すべての条件を満たす格子はなし', noResultsHint: '条件の削除、または範囲の拡大が必要', label: 'ラベル', reverse: 'ラベルの順序を反転', nameOrRef: '名前・文献',
  first: '最初', previous: '前へ', next: '次へ', last: '最後',

  notFound: '該当する格子なし', notFoundText: t => `ラベル、通し番号、指紋が ${t} の格子はなし。`, backToResults: '検索結果',
  invariants: '不変量', common: '一覧の全格子に共通の値', commonText: '次元 32、行列式 1、最小ノルム 4、最短ベクトルの個数 146,880',
  autOrder: '位数', structure: '群', onThisPage: 'このページの内容', copyLabel: 'ラベルをコピー', cite: '引用方法',
  notComputed: '未計算', elements: '含まれる元',
  groupKind: '種別', kind: {abelian: '可換', two: c => `2-群、非可換、冪零クラス ${c}`, nilpotent: '冪零、非可換', solvable: '可解、冪零でない', insoluble: '非可解', perfect: '非可解、完全群'},
  center: '中心', trivialGroup: '自明', coreText: (n, c, z) => `位数 ${n}、冪零クラス ${c}、中心 ${z}`, classes: '共役類の個数',
  format: '形式', plain: 'テキスト', jsonRow: 'データファイルの行（JSON）', copy: 'コピー', copied: 'コピー完了', copyFailed: 'コピー失敗', frameNote: `大きさ ${m`k`} ごとのフレームの個数 ${m`a_k`}。最大の大きさ ${K} まで。`, copyAll: 'リスト形式でコピー', jsonFile: 'JSON ファイル',
  generators: '自己同型群の生成元', generatorsNote: `上の Gram 行列 ${m`G`} に対して ${m`gᵀGg = G`} を満たす整数行列 ${m`g`}。列ベクトルに作用する。`,
  toggle: (open, n) => `生成元 ${n} 個を${open ? '非表示' : '表示'}`,
  literature: '文献', samePages: l => `同じ格子の別ページ：${l}`, sourceTitle: '生成方法', computation: '計算',

  tablesIntro: '格子の個数の集計。各個数は、該当する格子の検索結果へのリンク。', byK: `最大フレームの大きさ ${K} ごとの個数`, byAut: `自己同型群の位数 ${ORD} ごとの個数`, lattices: '格子の個数',

  identifyTitle: '格子の同定', identifyIntro: term => `手元の格子と同型な格子を、一覧から特定。判定の基準は${term('フレームの分布', 'dist')}（一致すれば同型、異なれば非同型）。Gram 行列からの計算は手元のコンピューター、一覧との照合はこのページで実行。`,
  step1: 'Gram 行列から指紋を計算', step1Text: (kit, doi) => `使用するプログラムは、${kit}（データセット ${doi} にも収録）の <code>identify.py</code>。入力は任意の基底の Gram 行列、出力は指紋とフレームの分布。計算時間は約2分。Python 3.8 以降と NumPy（<code>pip install numpy</code>）が必要。より速い C 版の使い方は、検証キットの README に記載。`,
  gramFile: lattice => `<code>gram.txt</code> の内容は、行ごとに並べた行列の 1,024 個の成分。角括弧とコンマは無視するため、Sage、Magma、PARI/GP の出力をそのまま使用可能。入力例：${lattice}からテキスト形式でコピーした Gram 行列。`,
  outputLine: '出力は、1つの行列につき1行。指紋の後に、角括弧で囲んだフレームの分布が続く。行全体をコピーして、次の手順で使用。入力例に対する出力：',
  kit: '検証キット', anyLattice: '格子のページ',
  step2: '一覧と照合', identifyHint: 'identify.py の出力、指紋、フレームの分布のいずれか', identifyHelp: `<code>identify.py</code> の出力の行全体、または指紋とフレームの分布の一方だけを入力。指紋は16進32桁。フレームの分布は ${m`a_1, a_2, …, a_kmax`} の形で、コンマまたは空白区切りの整数。0 は省略不可、[ ] は省略可。`, fill: '例を入力', exampleFailed: '例の読み込みに失敗。通信状態を確認して再試行。', found: '同型な格子：',
  badInput: 'フレームの分布ではない入力。有効な形式は、コンマまたは空白区切りの0以上の整数（32個以下）、16進32桁、identify.py の出力の1行。',
  mismatch: '指紋とフレームの分布が対応しない行。出力の行全体を再度コピーする必要がある。',
  notFrame: (got, want) => `フレームの分布ではない入力。${m`Σ k·a_k`} の値は ${got}（正しい値は ${want}）。`, noFingerprint: t => `指紋が ${t} の格子はなし。`,

  dataIntro: (doi, license) => `このサイトが直接読み込む公開データファイル。1行が1つの格子を表す JSON で、ラベルの順。同じファイルと、一覧を検証するプログラムを Zenodo で公開：${doi}。ライセンス：${license}。`,
  choose: '用途別のデータ', choice: {whole: '全格子の Gram 行列と不変量', table: '全格子の不変量のみ（統計など）', one: 'プログラムから個別の格子を取得'}, choiceOne: '格子ごとのアドレスで JSON を取得', parts: (n, gb) => `${n} ファイル、${gb} GB`,
  complete: 'Gram 行列を含む全データ', completeText: (files, rows, gb) => `${files} 個のファイルに分割した、全 ${rows} 個の格子の一覧。合計 ${gb} GB。1行に1つの JSON を並べ、gzip で圧縮した形式。順序はラベルの順（ラベルの数値を左から比較し、小さいものが先）。各ファイルは単独で読み込み可能。`,
  mirror: doi => `このサイトからダウンロードできない場合は、Zenodo の同じファイルを利用：${doi}。`,
  fetchAll: '全ファイルの一括ダウンロード', fetchAllText: files => `${files} 個のファイルを現在のディレクトリにダウンロードし、SHA-256 を照合するコマンド。macOS では <code>sha256sum -c</code> の代わりに <code>shasum -a 256 -c</code> を使用。`,
  file: 'ファイル', labels: '最初と最後のラベル', size: 'サイズ', allTable: '全格子の表',
  allTableText: (file, size, sha) => `${file}（${size}）：全格子のラベル、通し番号、${ORD}、2-階数、${K}、${m`a_9, …, a_32`}。Gram 行列はなし。SHA-256: ${sha}`,
  byProgram: 'プログラムによる1格子の取得', byProgramText: '格子のページのアドレスの末尾に <code>.json</code> を付けて、データファイルの該当行を取得。ラベルの代わりに通し番号も使用可能（例：<code>L/1000000.json</code>）。', fields: 'データの項目',
  field: {
    aut_order: `${ORD}。2<sup>53</sup> を超える格子が1つあるため、任意精度の整数として読み込む必要がある。`,
    two_rank: some => `${AUT} の 2-階数${some ? '。未計算の場合、この項目はない' : ''}。`,
    element_types: `次のうち ${AUT} に含まれるもの：奇素数位数の元、${m`−1`} 以外の対合、${m`g² = −1`} となる元 ${m`g`}。`,
    a: `フレームの分布 ${m`a_1, …, a_kmax`}。`,
    source: list => `Gram 行列の生成方法。この格子を発見した計算のうち、${list} の順で先頭のもの。実際に最初に発見した計算とは限らない。`,
    names: '出典を示さずに使う名前（BW32 など）。',
    literature: 'この格子が現れる文献。文献のキーと、その文献での呼び名。',
    gram_lower: 'Gram 行列の下三角部分を行ごとに並べたもの（528個の整数）。',
    nontrivial: `${MATH.nontrivial} の場合のみ：群の Small Groups Library の番号と名前（あるもののみ）、生成元（32 × 32 行列）。`,
    label_v2: url => `（廃止）${MATH.nontrivial} の場合のみ：<a href="${url}">以前のリポジトリ</a>のデータベース、バージョン2（<code>database-v2</code>）でのラベル。「v2」はそのデータベースのバージョン番号。現在のラベルは項目 <code>label</code>。`,
  },

  video: {name: '解説動画', id: '0HsS9OmGbMU', title: '32次元の極値偶ユニモジュラー格子の分類', play: '動画を再生',
    text: '分類を証明した論文の解説。11,044,268 個の同型類で全部だといえる理由、格子を見つけた方法、完成したリストからわかることが主な内容。格子の定義と24次元の Niemeier 格子から始まり、最後はこのサイトの使い方。前提知識の目安は、線形代数と群の基礎。約28分、日本語。',
    watch: 'YouTube で見る', other: ['英語版', 'LCGTOqqLnXg', 'en'], chapters: '目次', list: [[0, 'はじめに'], [31, '格子と主定理'], [383, '質量による完全性'], [516, 'フレームと指紋'], [626, `${m`Aut L ≠ {±1}`} の格子の分類`], [853, `${m`Aut L = {±1}`} の格子の列挙`], [1080, '証明の完結'], [1129, '結果'], [1293, 'データと検算'], [1414, 'このサイトの使い方']]},
  content: '内容', contentText: n => `ノルム 2 のベクトルを持たない32次元偶ユニモジュラー格子の同型類、全 ${n} 件。1つの同型類につき1件を収録。`,
  completeness: '完全性', completenessText: `収録した格子は、フレームの分布が互いに異なるため、どの2つも同型でない。全件にわたる ${m`1/|Aut L|`} の和は、${KING} が計算した、これらの格子の質量 ${MASS} に等しい。位数 ${ORD} の根拠は、${MATH.nontrivial} の格子の分類。`,
  definitions: '定義', citation: '引用', citationText: label => `一覧や個々の格子を利用した場合は、データセットを引用し、格子をラベル（例：${label}）で表記。定理や手法を利用した場合は、論文を引用。著者名は Zenodo の記録に記載。`,
  paper: '論文', paperPdf: 'PDF（英語版と日本語訳）', paperSource: 'TeX ソース', dataSet: 'データセット', computations: '計算記録', version: 'version 1', code: 'ソースコード', codeText: repo => `プログラム、論文のソース、Lean による証明の公開先：${repo}。`,
};

export const TEXT = {en, ja};
