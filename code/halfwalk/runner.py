"""Use the unchanged t1walk checkpoint and output routines with one replacement inside the loop."""
import hashlib
from pathlib import Path
import sys
import tempfile

from walk import Carry,old


def walker():
    source = Path(old.__file__).read_bytes()
    if hashlib.sha256(source).hexdigest()!='95902aff0bbfe4b59c5c347282e6e17611e2fca1aed2ce57059048e896d4af4f':
        raise ValueError('review changes to t1walk before use')
    code = source.decode()
    code = code[code.index('def main('):code.index("if __name__")]
    before = """G, tries = nb.random_step(G, random.Random(f'c:{TAG}:{seed}-s{step}'))
                d = t1(G)"""
    after = """G, d, _ = carry.step(G, random.Random(f'c:{TAG}:{seed}-s{step}'),
                                     random.Random(f'c:{TAG}:{seed}-s{step+1}'))"""
    if code.count(before)!=1:
        raise ValueError('step not found')
    with tempfile.TemporaryDirectory(prefix='halfwalk-') as tmp:
        scope = dict(vars(old),carry=Carry(tmp))
        exec(compile(code.replace(before,after),old.__file__,'exec'),scope)
        scope['main'](sys.argv[1],int(sys.argv[2]),int(sys.argv[3]) if len(sys.argv)>3 else 0)


if __name__=='__main__':
    walker()
