# sage read.sage FILE (.jsonl or .jsonl.gz): read every row, check det G = 1 and g^T G g = G, print label, |Aut L|, k_max and the trace of G
import gzip, json, sys

def gram(row):
    g = row["gram_lower"]
    return matrix(ZZ, 32, 32, lambda i, j: g[max(i, j)*(max(i, j) + 1)//2 + min(i, j)])

open_text = gzip.open if sys.argv[1].endswith(".gz") else open
for row in map(json.loads, open_text(sys.argv[1], "rt")):
    G = gram(row)
    assert G.det() == 1 and G.is_positive_definite()
    assert all(g.transpose()*G*g == G for g in (matrix(ZZ, g) for g in row.get("generators", [])))
    print(row["label"], row["aut_order"], row["k_max"], G.trace())
