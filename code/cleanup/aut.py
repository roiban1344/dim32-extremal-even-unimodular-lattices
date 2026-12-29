"""|Aut L| of each clean-up candidate (RULES 5.6 (c)) by PARI qfauto, one process per candidate (one core each; slow:
> 30 min on a Xeon core). AWS: launch.py aut IDX --job aut (cloud/aws/userdata.sh), output out/aut/<name>/aut.jsonl.
  python3 aut.py candidates.jsonl [OUT]   (lab research/rank32/crosscheck-1227/data/cleanup/candidates.jsonl)
Writes one line per candidate as each finishes: {"fp", "aut": order, "sec"}. Order 2 means Aut L = {+-1}.
Env AUT_MEM (bytes, default 2e9): PARI stack to start with; AUT_MAX (default 8e9): the most it may grow to."""
import json, multiprocessing as mp, os, sys, time


def one(r):
    import cypari2
    pari = cypari2.Pari(); pari.allocatemem(int(float(os.environ.get('AUT_MEM', '2e9'))))
    pari.default('parisizemax', int(float(os.environ.get('AUT_MAX', '8e9'))))
    u = r['gram']; G = [[0] * 32 for _ in range(32)]; k = 0
    for i in range(32):
        for j in range(i, 32):
            G[i][j] = G[j][i] = u[k]; k += 1
    t = time.time(); a = pari.qfauto(pari.matrix(32, 32, [x for row in G for x in row]))
    return {'fp': r['fp'], 'aut': int(a[0]), 'sec': round(time.time() - t, 1)}


def main(src, out=None):
    rows = [json.loads(l) for l in open(src) if l.strip()]
    f = open(out, 'a') if out else sys.stdout
    with mp.Pool(len(rows)) as p:
        for d in p.imap_unordered(one, rows):
            f.write(json.dumps(d) + '\n'); f.flush()


if __name__ == '__main__':
    main(*sys.argv[1:3])
