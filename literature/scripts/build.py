"""Build the table of lattices of the literature, one row per lattice named in a source.

usage: python3 build.py S_FP FULL_FPS [OUTDIR]

  S_FP      s-fp-143329.jsonl.gz: label (database-v2), fingerprint and hist0 of the 143,329 lattices with |Aut L| > 2
  FULL_FPS  a text file with the 11,044,268 fingerprints of the full list, one per line (see README.md)
  OUTDIR    default: the directory above this script

Reads data/computed.jsonl (fingerprints of lattices built from the data of a source, by fptop) and
data/harada2011-D32.tsv. Writes sources.csv, occurrences.csv, lattices.csv and literature.json.
"""
import csv, gzip, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.dirname(HERE)
DATA = os.path.join(os.path.dirname(HERE), 'data')

# ---------------------------------------------------------------- sources
# read: "read" (we read the cited place), "via" (known to us only through another source), "not obtained"
SOURCES = [
    ("KV89", "H. Koch, B. B. Venkov, Über ganzzahlige unimodulare euklidische Gitter, J. reine angew. Math. 398 (1989) 144-168", "Satz 10, §2.2-2.3, Tabelle 2", "read",
     "the extremal lattices of neighbour defect 0: the code lattices of the five doubly even self-dual codes of length 32 and minimum weight 8", 5),
    ("KV91", "H. Koch, B. B. Venkov, Über gerade unimodulare Gitter der Dimension 32, III, Math. Nachr. 152 (1991) 191-213", "", "not obtained",
     "rank 32, continuation of KV89", None),
    ("KN93", "H. Koch, G. Nebe, Extremal even unimodular lattices of rank 32 and related codes, Math. Nachr. 161 (1993) 309-319", "Thm 1, Table 1", "read",
     "the twelve codes of Table 1: the ten extremal lattices of neighbour defect 8 and two of neighbour defect 0", 12),
    ("BN97", "C. Bachoc, G. Nebe, Classification of two genera of 32-dimensional lattices of rank 8 over the Hurwitz order, Experiment. Math. 6 (1997) 151-162", "Thm 5.1, Rem. 5.2, Table 4", "read",
     "the extremal lattices with a structure over the Hurwitz order", 3),
    ("Neb98q", "G. Nebe, Finite quaternionic matrix groups, Represent. Theory 2 (1998) 106-223", "§21, Thm 21.1", "read",
     "rational irreducible maximal finite subgroups of GL_32(Q) with an invariant even unimodular lattice of minimum 4", 4),
    ("NS", "G. Nebe, N. J. A. Sloane, A Catalogue of Lattices, https://www.math.rwth-aachen.de/~Gabriele.Nebe/LATTICES/", "the 25 extremal pages of dimension 32", "read",
     "Gram matrices of extremal lattices of rank 32 (25 pages, 19 lattices)", 19),
    ("BB92", "C. Bachoc, C. Batut, Étude algorithmique de réseaux construits avec la forme trace, Experiment. Math. 1 (1992) 183-190", "§2, m = 51", "read",
     "a unimodular trace form lattice over Z[zeta_51], given by the first row of its Gram matrix", 1),
    ("Hen13", "A. Henn, M. Hentschel, A. Krieg, G. Nebe, On the classification of lattices over Q(sqrt(-3)) which are even unimodular Z-lattices of rank 32, Int. J. Math. Math. Sci. 2013, Art. 837080 (author version 2013-01-22)", "Thm 1, Table 4 rows 70-80, Rem. 3(a)", "read",
     "the extremal lattices with an automorphism of order 3 without fixed vectors", 11),
    ("Jur15", "M. Jürgens, Nicht-Existenz und Konstruktion extremaler Gitter, Dissertation, TU Dortmund 2015", "Satz 3.6.9 and the table before it", "read",
     "the extremal lattices from the genus of Hermitian Z[zeta_17]-lattices of rank 2", 4),
    ("Que81", "H.-G. Quebbemann, Zur Klassifikation unimodularer Gitter mit Isometrie von Primzahlordnung, J. reine angew. Math. 326 (1981) 158-170", "Beispiel (3.10) 3)", "read",
     "the extremal even unimodular lattices of rank 32 with an automorphism of order 31", 2),
    ("Que92", "H.-G. Quebbemann, Unimodular lattices with isometries of large prime order II, Math. Nachr. 156 (1992) 219-224", "(quoted in Jur15, §3.6)", "via",
     "the extremal even unimodular lattices of rank 32 with a structure over Z[zeta_68] (an automorphism with characteristic polynomial Phi_68)", 3),
    ("Cou95", "R. Coulangeon, Réseaux unimodulaires quaternioniens en dimension <= 32, Acta Arith. 70 (1995) 9-24; with G. Nebe, Golden lattices, arXiv:1203.2755, §3.4", "Cou95 §1; Neb13 §3.4", "read",
     "the two irreducible extremal lattices of rank 32 over the icosian ring, Lambda_1 and Lambda_2", 2),
    ("Che13", "H. Chen, arXiv:1306.1432v8", "§§12-13", "read",
     "four extremal lattices proposed as possibly new", 4),
    ("Har11", "M. Harada, On the residue codes of extremal Type II Z4-codes of lengths 32 and 40, arXiv:1104.3925 (author version 2011-05-17)", "Prop. 3.1, Fig. 1, §3.3, Prop. 3.7", "read",
     "Construction A4 lattices of extremal Type II Z4-codes: C32,7..C32,15 (Fig. 1), D32,1..D32,80 (§3.3, z4-32.txt), and the unique code with residue code RM(1,5) (Prop. 3.7)", 90),
    ("BCDYY25", "P. Boyvalenkov, D. Cherkashin, P. Dragnev, D. Yorgov, V. Yorgov, On T-avoiding spherical codes and designs in R^32, arXiv:2512.23092", "§3.3", "read",
     "seven orders |Aut L| of the 19 extremal lattices of rank 32 in the Magma database", None),
    ("GH99", "P. Gaborit, M. Harada, Construction of extremal Type II codes over Z4, Des. Codes Cryptogr. 16 (1999) 257-269", "", "not obtained",
     "extremal Type II Z4-codes of length 32 (with Har98 and PSQ97: 57 codes known in 2011 [Har11, §3.1])", None),
    ("PSQ97", "V. Pless, P. Solé, Z. Qian, Cyclic self-dual Z4-codes, Finite Fields Appl. 3 (1997) 48-69", "§6(v)", "read",
     "the extended cyclic Type II codes C~31,1..C~31,5 of length 32: three new ones, the QR code and the RM code", 5),
    ("BSBM97", "A. Bonnecaze, P. Solé, C. Bachoc, B. Mourrain, Type II codes over Z4, IEEE Trans. Inform. Theory 43 (1997) 969-976", "", "via",
     "the code C5,1 with residue code RM(1,5)", 1),
    ("BR96", "M. Blaschke-Requate, Dissertation, Universität Bielefeld 1996 (quoted by Scharlau-Schulze-Pillot, Extremal lattices, 2013 revision, p. 17)", "", "not obtained",
     "seven pairwise non-isometric extremal lattices of neighbour defect 12", 7),
    ("OO", "M. Oura, M. Ozeki, Kanazawa University repository hdl 2297/44886", "", "read",
     "the Siegel theta series of degree 4 separates the five code lattices of KV89", 5),
    ("Oze86", "M. Ozeki, On even unimodular positive definite quadratic lattices of rank 32, Math. Z. 191 (1986) 283-291", "Problem 3", "read",
     "asks for all classes of rank 32 without roots and their automorphism groups", None),
    ("Kin03", "O. King, A mass formula for unimodular lattices with no roots, Math. Comp. 72 (2003) 839-863", "Table 1, empty root system", "read",
     "the mass of the rootless even unimodular lattices of rank 32", None),
]

# ---------------------------------------------------------------- occurrences
# (source, locus, object, lattice, method, evidence)
# lattice: "v2:<label>" (database-v2), "fp:<name>" (data/computed.jsonl), or None (not identified)
# method:  isometry      explicit integral isometry to a Gram matrix of the source (grade 1 of App. A of the first paper)
#          code          same code up to equivalence by canonical forms (grade 2)
#          classification forced by two complete classifications and an invariant that separates them (grade 3)
#          invariants    agreement of invariants only (grade 4)
#          fingerprint   the lattice built from the data of the source has the fingerprint of exactly one row of the full list
#          group         a computation in Aut L of the list decides it (see evidence)
#          count         forced by a count stated in the source
#          none          not identified (reason in evidence)
BW, KVF, S1, S2, LP, QR, L32 = ("v2:32.48126558103142400.1", "v2:32.91321742131200.1", "v2:32.16911433728.1",
                                "v2:32.1509949440.1", "v2:32.1244160000.1", "v2:32.975175680.1", "v2:32.74317824.1")
KN = {"S1": S1, "S2": S2, "S3": "v2:32.26542080.1", "C1": "v2:32.44040192.1", "C2": "v2:32.393216.1", "C3": "v2:32.262144.1",
      "C4": "v2:32.196608.2", "C5": "v2:32.16384.1", "G1": "v2:32.245760.1", "G2": "v2:32.12288.1", "G3": "v2:32.294912.1",
      "G4": "v2:32.589824.1"}
HEN = {70: BW, 71: LP, 72: L32, 73: KN["S3"], 74: "v2:32.1548288.1", 75: "v2:32.58752.1", 76: "v2:32.20736.1",
       77: "v2:32.16128.1", 78: "v2:32.11520.1", 79: "v2:32.9216.2", 80: "v2:32.5184.1"}
JUR = {1: "v2:32.4896.1", 2: "v2:32.19584.1", 3: "v2:32.58752.1", 4: BW}
A1 = "first paper, App. A, Table A1"
# names for the `names` field of the full list (data/README.md): the usual names in the literature
NAMES = {BW: ["BW32"], KVF: ["code lattice of F (KV89)", "KV32F"], S1: ["S1 (KN93)", "code lattice of U (KV89)", "KV32U"],
         S2: ["S2 (KN93)", "code lattice of G (KV89)", "KV32G"], LP: ["Lambda'32", "Lambda1 (Cou95)"], QR: ["QR32", "code lattice of QR (KV89)"],
         L32: ["Lambda32"], "v2:32.322560.1": ["[4.L3(4).2^2]_(32,2) (Neb98q)"], "v2:32.4896.1": ["L1 (Jur15)"], "v2:32.19584.1": ["L2 (Jur15)"],
         "v2:32.58752.1": ["L3 (Jur15)", "Hen13 no. 75"]}
NAMES[BW] += ["Lambda''32", "Lambda2 (Cou95)"]
for k in ("S3", "C1", "C2", "C3", "C4", "C5", "G1", "G2", "G3", "G4"):
    NAMES.setdefault(KN[k], []).append(f"{k} (KN93)")
for r in (74, 76, 77, 78, 79, 80):
    NAMES.setdefault(HEN[r], []).append(f"Hen13 no. {r}")
OCC = []
def occ(*a): OCC.append(a)

for name, lat, ns in (("QR", QR, "KV32QR"), ("RM = RM(2,5)", BW, "BW32"), ("G", S2, "KV32G"), ("U", S1, "KV32U"), ("F", KVF, "KV32F")):
    occ("KV89", "Satz 10", f"code lattice of the code {name}", lat, "isometry", f"{A1}: [NS] {ns} mapped onto the lattice by an integral isometry")
for k in ("S1", "S2", "S3", "C1", "C2", "C3", "C4", "C5", "G1", "G2", "G3", "G4"):
    ev = f"{A1}: the code of Table 1 matched by canonical forms; also [NS] KV32{ {'S1': 'U', 'S2': 'G'}.get(k, k)} (isometry)"
    if k in ("C1", "C5"):
        ev += "; the printed word c corrected in two coordinates"
    occ("KN93", "Table 1", f"lattice {k}", KN[k], "code", ev)
for r, lat in HEN.items():
    occ("Hen13", f"Table 4, row {r}", f"row {r}", lat, "classification",
        f"{A1}: both lists of type 3-(16,0)-0 are complete and the eleven |U| agree value by value")
for name, lat in (("Lambda_32", L32), ("Lambda'_32", LP), ("Lambda''_32 = BW32", BW)):
    occ("BN97", "Thm 5.1", name, lat, "classification" if lat != BW else "invariants", f"{A1}")
for page, lat in (("dim32f1", BW), ("dim32f3", LP), ("dim32f5", "v2:32.322560.1"), ("dim32f6", "v2:32.58752.1")):
    occ("Neb98q", "§21, Thm 21.1", f"lattice of the group of [NS] page {page}", lat, "isometry", f"{A1}: via the [NS] page {page}")
for page, lat in (("BW32", BW), ("KV32F", KVF), ("KV32U", S1), ("KV32G", S2), ("BN32q", LP), ("KV32QR", QR), ("BN32p", L32),
                  ("KV32C1", KN["C1"]), ("KV32S3", KN["S3"]), ("KV32G4", KN["G4"]), ("KV32C2", KN["C2"]), ("dim32f5", "v2:32.322560.1"),
                  ("KV32G3", KN["G3"]), ("KV32C3", KN["C3"]), ("KV32G1", KN["G1"]), ("KV32C4", KN["C4"]), ("L_32.2", "v2:32.58752.1"),
                  ("KV32C5", KN["C5"]), ("KV32G2", KN["G2"])):
    occ("NS", f"page {page}", f"page {page}", lat, "isometry", f"{A1}: bliss isometry checked in integers (calc. C33)")
for page, lat, first in (("KV32RM", BW, "BW32"), ("BN32r", BW, "BW32"), ("BN32s", BW, "BW32"), ("dim32f1", BW, "BW32"),
                         ("dim32f3", LP, "BN32q"), ("dim32f6", "v2:32.58752.1", "L_32.2")):
    occ("NS", f"page {page}", f"page {page}", lat, "fingerprint",
        f"another page of the lattice of page {first}: the Gram matrix of the page is even, unimodular and extremal and has the fingerprint of that row")
occ("BB92", "§2, m = 51", "trace form lattice over Z[zeta_51]", "v2:32.58752.1", "isometry", f"{A1}: isometric to L_3 of Jur15 (calc. C33)")
for i, lat in JUR.items():
    occ("Jur15", "Satz 3.6.9", f"L_{i}", lat, "classification", f"{A1}: complete lists of type 17-(2,0)-0 on both sides, |Aut L| = |O(L_i)| distinct")
occ("Que81", "Beispiel (3.10) 3)", "extremal lattice with an automorphism of order 31 (1 of 2)", BW, "count",
    "the full list has exactly two lattices with 31 | |Aut L|; the source has exactly two")
occ("Que81", "Beispiel (3.10) 3)", "extremal lattice with an automorphism of order 31 (2 of 2)", QR, "count",
    "the full list has exactly two lattices with 31 | |Aut L|; the source has exactly two")
for lat in ("v2:32.19584.1", "v2:32.58752.1"):
    occ("Que92", "via Jur15 §3.6", "extremal lattice with a Z[zeta_68]-structure", lat, "group",
        "Aut L has elements with g^34 = -1 and characteristic polynomial Phi_68 (576 in 32.19584.1, 1728 in 32.58752.1; scripts/order68.py); "
        "32.4896.1 (Aut L = SL(2,17)) has none; a lattice with such g has 17 | |Aut L|, and only four lattices of the list have that")
occ("Que92", "via Jur15 §3.6", "extremal lattice with a Z[zeta_68]-structure", BW, "group",
    "Aut BW32 has an element g with g^34 = -1 and characteristic polynomial Phi_68 (found among random products of the generators "
    "of the row; scripts/bw68.py checks Phi_68(g) = 0 as h = -g^2, h^17 = 1, 1 + h + ... + h^16 = 0). With the two above and none "
    "in 32.4896.1, these are the three lattices of the source (read through Jur15)")
occ("Cou95", "Cou95 §1; Neb13 §3.4", "Lambda_1, Aut_Z[theta] = (⊗^4 SL_2(5)):S_4", LP, "classification",
    "a unit h of order 5 of the icosian ring gives type 5-(8,0)-0; |C(h)| in Aut_Z[theta] is 12,960,000 and divides |U(Z)| only for Z_1, "
    "a structure of 32.1244160000.1, in the complete list of type 5-(8,0)-0 (scripts/icosian.py)")
occ("Cou95", "Cou95 §1; Neb13 §3.4", "Lambda_2, Aut_Z[theta] = SL_2(5) ⊗ 2^{1+6}_-.O_6^-(2)", BW, "classification",
    "as for Lambda_1: |C(h)| = 10 * 2^7 * 25920 / 2 = 16,588,800 (O_6^-(2) the simple group of order 25920, ATLAS notation) divides |U(Z)| "
    "only for Z_7, a structure of BW32 (|U(Z_7)| = 16,588,800 exactly). With the full orthogonal group of order 51840 no Z would fit, "
    "contradicting the complete list, so this reading of the notation is forced (scripts/icosian.py)")
for i, lat in ((1, BW), (2, BW), (3, L32), (4, "v2:32.1548288.1")):
    occ("Che13", "§§12-13", f"Chen_{i}", lat, "fingerprint", f"an integral isometry; the fingerprint of chen_{i} (computed here) is that row")
occ("Har11", "Prop. 3.7", "the extremal Type II Z4-code with residue code RM(1,5)", BW, "fingerprint", "an integral isometry; fingerprint computed here")
occ("BSBM97", "(via Har11 §3.1)", "C5,1, residue code RM(1,5)", BW, "count",
    "Har11 Prop. 3.7: the extremal Type II Z4-code of length 32 with residue code RM(1,5) is unique up to equivalence")
for k in range(7, 16):
    occ("Har11", "Fig. 1", f"C32,{k} (residue code of dimension {k})", f"fp:harada_C32_{k}", "fingerprint",
        "matrix A read from Fig. 1 (scripts/harada_fig1.py), lattice (1/2){x : x mod 4 in C}; fingerprint computed here")
for i in range(1, 81):
    occ("Har11", "§3.3, z4-32.txt", f"D32,{i}", f"fp:harada_D32_{i}", "fingerprint",
        "generator matrix [I16 | M_i] from z4-32.txt (author's page, not redistributed); fingerprint computed here")
occ("BCDYY25", "§3.3", "seven orders |Aut L| of the Magma database", None, "invariants",
    f"{A1}: the orders are those of the five code lattices, Lambda'_32 and G_2 of KN93; the source does not say which order belongs to which code")
OO_F4 = {"QR": 83607000, "RM": 293117400, "G": 90365400, "U": 88399320, "F": 138288600}  # F_4/3 from the rows
for name, lat in (("QR", QR), ("RM", BW), ("G", S2), ("U", S1), ("F", KVF)):
    occ("OO", "Table 6", f"code lattice of {name}", lat, "invariants",
        f"the five lattices are those of KV89; F_4/3 = {OO_F4[name]:,} from the a of the row (F_4 = sum C(k,4) a_k, 2^4 4! F_4 = a(T_D4, L)) "
        "equals the coefficient of D_4 in Table 6 divided by |O(D_4)| = 1152; the other coefficients were not recomputed: "
        "this one already separates the five lattices, and the classification does not use the comparison")
occ("BR96", "", "seven extremal lattices of neighbour defect 12", None, "none", "source not obtained (no copy online). By Proposition 7.2(v) of the paper the neighbour defect is 32 - k_max, so the list has 62 lattices of neighbour defect 12 (k_max = 20); which seven the source means cannot be decided without it")
occ("GH99", "", "extremal Type II Z4-codes of length 32", None, "none", "source not obtained (Springer, no open copy found)")
for i, what in enumerate(("residue code of dimension 6; = C5,1 of BSBM97", "residue code of dimension 11", "residue code of dimension 11",
                          "extended QR code", "extended RM code"), 1):
    occ("PSQ97", "§6(v)", f"C~31,{i} ({what})", f"fp:psq97_C31_{i}", "fingerprint",
        "lattice (1/2){x : x mod 4 in C} from the generator polynomials of the source (scripts/psq97.py); fingerprint computed here"
        + (". The source says only that it is one of the two lattices of C~31,4 and C~31,5" if i < 4 else ""))
occ("KV91", "", "", None, "none", "source not obtained (MPIM preprint server down until about 2027-01-03)")
occ("Kin03", "Table 1", "rootless mass of rank 32", None, "invariants",
    "aggregate: the sum of 1/|Aut L| over the 11,044,268 rows equals the mass exactly (final check of 2026-12-27)")
occ("Oze86", "Problem 3", "all rootless classes of rank 32 and their groups", None, "invariants", "aggregate: answered by the full list")


def main():
    s_fp, full_path = sys.argv[1], sys.argv[2]
    S = {}
    for l in gzip.open(s_fp, 'rt'):
        d = json.loads(l); S[d['label']] = (d['fp'], d['hist0'])
    by_fp = {v[0]: k for k, v in S.items()}
    full = set(x.strip() for x in open(full_path) if x.strip())
    assert len(full) == 11044268, len(full)
    comp = {}
    for l in open(os.path.join(DATA, 'computed.jsonl')):
        d = json.loads(l); comp[d['name']] = d
    hd = {int(r['i']): r for r in csv.DictReader(open(os.path.join(DATA, 'harada2011-D32.tsv')), delimiter='\t')}

    def kmax(hist0):
        top = max(m for m, n in hist0)
        k = int(round((1 + (1 + 8 * top) ** 0.5) / 2)); assert k * (k - 1) // 2 == top
        return k, dict((m, n) for m, n in hist0)[top]

    lat_rows, occ_rows = {}, []
    for (src, locus, obj, ref, method, ev) in OCC:
        row = {"source": src, "locus": locus, "object": obj, "method": method, "evidence": ev}
        if ref is None:
            row.update(status="aggregate" if src in ("Kin03", "Oze86", "BCDYY25") else "not identified", fingerprint="", label_v2="")
            occ_rows.append(row); continue
        if ref.startswith("v2:"):
            lab = ref[3:]; fp, h = S[lab]
        else:
            c = comp[ref[3:]]
            assert c['extremal'], ref
            fp, h = c['fingerprint'], c['hist0']
            lab = by_fp.get(fp, "")
            if src == "Har11" and obj.startswith("D32,"):
                i = int(obj[4:]); want = hd[i]['label_v2']
                if want:
                    assert lab == want, (obj, lab, want)
                else:
                    assert lab == "" and hd[i]['aut'] == '2', (obj, lab)
        assert fp in full, (obj, fp)
        k, ak = kmax(h)
        row.update(fingerprint=fp, label_v2=lab, status="identified")
        occ_rows.append(row)
        L = lat_rows.setdefault(fp, {"fingerprint": fp, "label_v2": lab, "aut_order": int(lab.split('.')[1]) if lab else 2,
                                     "k_max": k, "a_kmax": ak, "sources": [], "objects": []})
        if src not in L["sources"]: L["sources"].append(src)
        L["objects"].append(f"{src}: {obj}")
        L.setdefault("names", NAMES.get(ref, []) if ref.startswith("v2:") else [])
    for L in lat_rows.values():
        L["label_prefix"] = f"32.{L['aut_order']}.{L['k_max']}.{L['a_kmax']}"
    lats = sorted(lat_rows.values(), key=lambda r: (-r['aut_order'], r['k_max'], r['a_kmax'], r['fingerprint']))

    src_rows = []
    for key, cit, locus, read, what, claimed in SOURCES:
        o = [r for r in occ_rows if r['source'] == key]
        ident = sum(r['status'] == 'identified' for r in o)
        if read == "not obtained" and not ident:
            st = "not obtained"
        elif key in ("Kin03", "Oze86"):
            st = "agrees (aggregate)"
        elif key == "BCDYY25":
            st = "agrees (orders only)"
        elif key == "OO":
            st = "all identified (degree 4 coefficient checked)"
        elif all(r['status'] == 'identified' for r in o):
            st = "all identified"
        else:
            st = "partly"
        src_rows.append({"source": key, "citation": cit, "locus": locus, "read": read, "object": what,
                         "claimed": "" if claimed is None else claimed, "rows": len(o), "identified": ident,
                         "lattices": len({r['fingerprint'] for r in o if r['fingerprint']}), "status": st})

    def wcsv(name, rows, cols):
        with open(os.path.join(OUT, name), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=cols, lineterminator='\n'); w.writeheader()
            for r in rows: w.writerow({c: (' | '.join(r[c]) if isinstance(r[c], list) else r[c]) for c in cols})
    wcsv('sources.csv', src_rows, ["source", "citation", "locus", "read", "object", "claimed", "rows", "identified", "lattices", "status"])
    wcsv('occurrences.csv', occ_rows, ["source", "locus", "object", "status", "method", "fingerprint", "label_v2", "evidence"])
    wcsv('lattices.csv', lats, ["fingerprint", "label_v2", "label_prefix", "aut_order", "k_max", "a_kmax", "names", "sources", "objects"])
    summary = {"full_list": {"rows": len(full)}, "sources": len(src_rows), "occurrences": len(occ_rows),
               "lattices": len(lats), "lattices_aut_gt_2": sum(r['aut_order'] > 2 for r in lats),
               "lattices_aut_2": sum(r['aut_order'] == 2 for r in lats),
               "not_in_full_list": 0}
    json.dump({"meaning": "Lattices of the literature matched with the full list; see README.md", "summary": summary,
               "sources": src_rows, "occurrences": occ_rows, "lattices": lats},
              open(os.path.join(OUT, 'literature.json'), 'w'), ensure_ascii=False, indent=1)
    print(json.dumps(summary))


if __name__ == '__main__':
    main()
