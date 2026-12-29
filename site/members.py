"""Write members.tsv and SHA256SUMS for a directory with lattices-NN.jsonl.gz.

usage: python3 members.py ROWS

Both files are in the data record; this program makes them again from the row files alone. members.tsv has one line per
gzip member, in the order of the rows, with four integers separated by tabs: the number of its first row (counted from 0
over all files), the file number NN (two digits), and its offset and length in the file in bytes. SHA256SUMS is in the
format of sha256sum. An existing file is compared, not overwritten. Standard library only, about 2 minutes on 4 cores."""
import hashlib
import sys
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path


def scan(path):
    """SHA-256 of the file, and offset, length and number of rows of every gzip member"""
    data, members, start = path.read_bytes(), [], 0
    while start < len(data):
        end, rows, member = start, 0, zlib.decompressobj(31)
        while not member.eof:
            if end == len(data):
                raise SystemExit(f"{path}: the last member is cut off")
            block = data[end:end + 65536]
            rows += member.decompress(block).count(b"\n")
            end += len(block) - len(member.unused_data)
        members.append((start, end - start, rows))
        start = end
    return hashlib.sha256(data).hexdigest(), members


def write(path, text):
    if not path.exists():
        path.write_text(text)
        print(f"{path}: written")
    elif path.read_text() == text:
        print(f"{path}: the existing file agrees")
    else:
        raise SystemExit(f"{path}: the existing file differs")


def main(rows):
    files, first, table, digests = sorted(Path(rows).glob("lattices-[0-9][0-9].jsonl.gz")), 0, [], []
    if not files:
        raise SystemExit(f"{rows}: no file lattices-NN.jsonl.gz")
    with ProcessPoolExecutor() as pool:
        for path, (digest, members) in zip(files, pool.map(scan, files)):
            digests.append((digest, path.name))
            for offset, length, n in members:
                table.append(f"{first}\t{path.name[9:11]}\t{offset}\t{length}\n")
                first += n
    write(Path(rows) / "members.tsv", "".join(table))
    digests.append((hashlib.sha256("".join(table).encode()).hexdigest(), "members.tsv"))
    write(Path(rows) / "SHA256SUMS", "".join(f"{d}  {n}\n" for d, n in digests))
    print(f"{first} rows, {len(table)} members, {len(files)} files")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
