"""Build the search files of the site from the published rows.

usage: python3 build.py ROWS OUT [--jobs 4]

ROWS holds lattices-NN.jsonl.gz, members.tsv and SHA256SUMS (see data/README.md): one row per line in label order, 64
rows per gzip member. The site reads the rows from these files unchanged; OUT gets the files it searches with:

  meta.json      groups of rows with equal (|Aut L|, k_max, a_kmax), names of groups, names of lattices and where
                 they occur in the literature (citations from ../literature/sources.csv), list of files
  members.bin    byte offset of every gzip member in its file (uint32)
  tK-M.bin       a_K of the rows with |Aut L| = 2 and k_max = M, for 9 <= K < M
  n-frames.bin   a_9, ..., a_32 of the other rows
  n-attr.bin     group, kinds of elements, earlier label and 2-rank of the other rows
  fp.bin         for every row bytes 3 to 8 of the fingerprint and the row number (uint32), sorted by fingerprint
  fp-index.bin   for every value of the first two bytes the number of the first record in fp.bin (65,537 uint32)
  lattices.csv.gz  label, number, |Aut L|, 2-rank, k_max and a_9, ..., a_32 of every row, for download

All integers are little-endian. t*, n-frames and n-attr are gzip of byte planes (all first bytes, all second bytes, ...).
The script stops if a digest, a label, a number, the order of the rows or a repeated fingerprint is wrong."""
import argparse, csv, gzip, hashlib, json, os
from concurrent.futures import ProcessPoolExecutor

import numpy as np

MEMBER = 64
CSV = "label,number,aut_order,two_rank,k_max," + ",".join(f"a_{k}" for k in range(9, 33)) + "\n"
KINDS = {"odd-prime": 1, "involution": 2, "square-minus-1": 4}


def read_file(job):
    path, digest, members, before = job     # before: number of rows in the earlier files
    data = open(path, "rb").read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise SystemExit(f"{path}: wrong SHA-256")
    n = sum(m[2] for m in members)
    low = np.zeros((n, 24), "<u4")           # a_9 ... a_32
    fps = np.zeros((n, 16), "u1")
    groups, names, other, table, i, last, end = [], [], [], [], 0, None, 0
    for offset, length, rows in members:
        if offset != end:
            raise SystemExit(f"{path}: member at {offset}, expected {end}")
        end = offset + length
        lines = gzip.decompress(data[offset:end]).split(b"\n")
        if len(lines) != rows + 1 or lines[-1]:
            raise SystemExit(f"{path}: {len(lines) - 1} rows in the member at {offset}, expected {rows}")
        for line in lines[:-1]:
            r = json.loads(line[:line.index(b',"gram_lower"')] + b"}")
            a, order = r["a"], r["aut_order"]
            key = (order, len(a), a[-1])
            number = int(r["label"].rsplit(".", 1)[1])
            if r["label"] != f"32.{order}.{len(a)}.{a[-1]}.{number}" or r["k_max"] != len(a):
                raise SystemExit(f"{r['label']}: label and invariants differ")
            if r["number"] != before + i + 1:
                raise SystemExit(f"{r['label']}: number {r['number']}, expected {before + i + 1}")
            if groups and groups[-1][0] == key:
                if number != groups[-1][1] + i - groups[-1][2] or a[::-1] <= last:
                    raise SystemExit(f"{r['label']}: wrong number or order")
            else:
                if groups and key <= groups[-1][0]:
                    raise SystemExit(f"{r['label']}: groups out of order")
                groups.append((key, number, i, a[::-1]))
            last = a[::-1]
            low[i, :max(0, len(a) - 8)] = a[8:]
            table.append(f"{r['label']},{r['number']},{order},{r.get('two_rank', '')},{len(a)},{','.join(map(str, a[8:]))}{',0' * (32 - max(len(a), 8))}\n")
            fps[i] = np.frombuffer(bytes.fromhex(r["fingerprint"]), "u1")
            if order > 2:
                full = json.loads(line)
                other.append((full.get("small_group_id"), full.get("group_name"),
                              sum(KINDS[t] for t in r["element_types"]), int(full["label_v2"].rsplit(".", 1)[1]),
                              r.get("two_rank", 0)))
            if r["names"] or r["literature"]:
                names.append((i, r["names"], r["literature"]))
            i += 1
    if end != len(data):
        raise SystemExit(f"{path}: {len(data) - end} bytes after the last member")
    return n, groups, last, names, low, fps, other, gzip.compress("".join(table).encode(), 6, mtime=0)


def planes(c):
    return np.frombuffer(c.tobytes(), "u1").reshape(len(c), -1).T.tobytes()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("rows")
    p.add_argument("out")
    p.add_argument("--jobs", type=int, default=os.cpu_count())
    o = p.parse_args()
    os.makedirs(o.out, exist_ok=True)
    digests = {n: d for d, n in (l.split() for l in open(os.path.join(o.rows, "SHA256SUMS")))}
    table = [[int(x) for x in l.split()] for l in open(os.path.join(o.rows, "members.tsv"))]
    files = sorted(n for n in digests if n.startswith("lattices-"))
    jobs, sizes = [], [os.path.getsize(os.path.join(o.rows, n)) for n in files]
    for k, n in enumerate(files):
        jobs.append([os.path.join(o.rows, n), digests[n], [], 0])
    for j, (first, k, offset, length) in enumerate(table):
        if first != MEMBER * j:
            raise SystemExit("members.tsv: every member but the last must have 64 rows")
        if not jobs[k][2]:
            jobs[k][3] = first
        jobs[k][2].append([offset, length, MEMBER])
    # the last member may be shorter
    offset, length, _ = jobs[-1][2][-1]
    with open(jobs[-1][0], "rb") as f:
        f.seek(offset)
        jobs[-1][2][-1][2] = gzip.decompress(f.read(length)).count(b"\n")

    groups, names, low, fps, other, csvs, start, last = [], [], [], [], [], [], 0, None
    with ProcessPoolExecutor(o.jobs) as ex:
        for n, runs, end, nm, lo, fp, ot, cs in ex.map(read_file, jobs):
            for j, (key, number, i, first) in enumerate(runs):
                if groups and groups[-1][0] == key:      # a group that continues from the previous file
                    if j or number != start + i - groups[-1][1] + 1 or first <= last:
                        raise SystemExit(f"{key}: wrong number or order between two files")
                elif number != 1 or groups and key <= groups[-1][0]:
                    raise SystemExit(f"{key}: the group does not start with 1, or is out of order")
                else:
                    groups.append((key, start + i))
            names += [[start + i, *x] for i, *x in nm]
            low.append(lo); fps.append(fp); other += ot; csvs.append(cs)
            start += n; last = end
    total = start
    trivial = next((s for (order, _, _), s in groups if order > 2), total)
    low, fps = np.concatenate(low), np.concatenate(fps)

    def write(name, data, pack=True):
        data = gzip.compress(data, 9, mtime=0) if pack else data
        with open(os.path.join(o.out, name + ".bin"), "wb") as f:
            f.write(data)
        return len(data)

    cols = {}
    starts = {}                              # k_max -> first row with |Aut L| = 2
    for (order, m, _), s in groups:
        if order == 2:
            starts.setdefault(m, s)
    for (m, s), e in zip(starts.items(), [*list(starts.values())[1:], trivial]):
        for k in range(9, m):
            c = low[s:e, k - 9]
            t = "u1" if c.max() < 256 else "<u2" if c.max() < 65536 else "<u4"
            cols[f"{k}-{m}"] = [np.dtype(t).itemsize, write(f"t{k}-{m}", planes(c.astype(t))), s, e - s]
    table_gz = gzip.compress(CSV.encode(), 6, mtime=0) + b"".join(csvs)
    with open(os.path.join(o.out, "lattices.csv.gz"), "wb") as f:
        f.write(table_gz)
    write("n-frames", planes(low[trivial:].T.copy().ravel()))
    kinds = {}
    group = [kinds.setdefault(json.dumps(x[:2]), len(kinds)) for x in other]
    write("n-attr", planes(np.array(group, "<u2")) + bytes(x[2] for x in other)
          + planes(np.array([x[3] for x in other], "<u4")) + bytes(x[4] for x in other))
    write("members", np.array([m[2] for m in table], "<u4").tobytes(), pack=False)

    half = fps.view(">u8").astype(np.uint64)
    order = np.lexsort((half[:, 1], half[:, 0]))
    s = fps[order]
    if (s[1:] == s[:-1]).all(1).any():
        raise SystemExit("repeated fingerprint")
    records = np.zeros((total, 10), "u1")
    records[:, :6] = s[:, 2:8]
    records[:, 6:] = order.astype("<u4").view("u1").reshape(-1, 4)
    write("fp", records.tobytes(), pack=False)
    prefix = s[:, 0].astype(np.int64) * 256 + s[:, 1]
    write("fp-index", np.searchsorted(prefix, np.arange(65537)).astype("<u4").tobytes(), pack=False)

    first = np.cumsum([0] + [len(j[2]) for j in jobs])
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "literature", "sources.csv"), encoding="utf-8") as f:
        citations = {r["source"]: r["citation"] for r in csv.DictReader(f)}
    sources = {k: citations[k] for k in sorted({s.split(": ")[0] for x in names for s in x[2]})}
    meta = {"total": total, "trivial": trivial, "member": MEMBER,
            "files": [{"name": n, "size": z, "sha256": digests[n], "first": int(f)} for n, z, f in zip(files, sizes, first)],
            "groups": [[str(key[0]), key[1], key[2], s] for key, s in groups],
            "groupNames": [json.loads(x) for x in kinds], "names": names, "sources": sources,
            "noRank": sum(x[4] == 0 for x in other), "cols": cols,
            "csv": {"name": "lattices.csv.gz", "size": len(table_gz), "sha256": hashlib.sha256(table_gz).hexdigest()}}
    with open(os.path.join(o.out, "meta.json"), "w") as f:
        json.dump(meta, f, separators=(",", ":"))
    print(f"{total} rows, {trivial} with |Aut L| = 2, {len(groups)} groups, {len(files)} files")


if __name__ == "__main__":
    main()
