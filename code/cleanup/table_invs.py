"""Write the TABLE_INVS file for t1walk.py: the invariants (info.json 'inv', = frames.comp_inv of the complement) of
the complement classes that have a table, by k.
  python3 table_invs.py OUT.json K=SRC ...   K is 12 or 13; SRC is a folder of class folders with info.json, a .tar.gz
  of them (local, or an S3 URL read as a stream), or a JSON {name: {"inv": ...}}."""
import glob, json, os, sys, tarfile


def from_tar(f, out):
    with tarfile.open(fileobj=f, mode='r|gz') as t:
        for m in t:
            if m.isfile() and m.name.endswith('info.json'):
                out.add(json.load(t.extractfile(m))['inv'])


def read(src, out):
    if src.startswith('s3://'):
        import boto3
        b, k = src[5:].split('/', 1)
        from_tar(boto3.client('s3').get_object(Bucket=b, Key=k)['Body'], out)
    elif src.endswith(('.tar.gz', '.tgz')):
        with open(src, 'rb') as f:
            from_tar(f, out)
    elif src.endswith('.json'):
        out.update(v['inv'] for v in json.load(open(src)).values())
    else:
        out.update(json.load(open(f))['inv'] for f in glob.glob(os.path.join(src, '**', 'info.json'), recursive=True))


def main(out, args):
    inv = {12: set(), 13: set()}
    for a in args:
        k, src = a.split('=', 1); n = len(inv[int(k)]); read(src, inv[int(k)])
        print(f'{a}: +{len(inv[int(k)]) - n}', file=sys.stderr)
    json.dump({str(k): sorted(v) for k, v in inv.items()}, open(out, 'w'))
    print(json.dumps({str(k): len(v) for k, v in inv.items()}))


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2:])
