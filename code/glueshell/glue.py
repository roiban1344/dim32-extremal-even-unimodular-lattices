"""Create the scanner input for a row, in the original build.build coordinates."""
from pathlib import Path
import sys

import numpy as np
import build
import prepare

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'twins'))
import pairs


class Family:
    def __init__(self, tab, t=0):
        self.gc, self.dc, m = prepare.load(tab)
        self.k = 32-len(self.gc)
        self.tag = prepare.tag(self.gc, self.dc, m)
        name = 'cand.bin' if self.k == 13 else f'cand_{t}.bin'
        self.cand = np.fromfile(tab/name, '<i4')

    def images(self, row):
        k = self.k
        return [int(self.cand[j]) for j in row[:k]]+[int(row[k])]

    def packet(self, row):
        c = self.images(row)
        b, g = pairs.basis(self.gc, self.dc, self.k, c)
        if (np.diag(g) % 2).any():
            raise ValueError('odd Gram')
        # z = G^{-1} b^t w for dual coordinates w on R + C.
        mt = pairs.ints(8*b*(build.M(g)**-1))
        values = [*g.flat, self.k, *self.tag, *c, *mt.flat]
        return g, (' '.join(map(str, values))+'\n').encode()


def main():
    import argparse
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('tab', type=Path)
    ap.add_argument('rows', type=Path)
    ap.add_argument('index', type=int)
    ap.add_argument('--t', type=int, default=0)
    args = ap.parse_args()
    f = Family(args.tab, args.t)
    rows = np.fromfile(args.rows, '<u2').reshape(-1, f.k+2)
    sys.stdout.buffer.write(f.packet(rows[args.index])[1])


if __name__ == '__main__':
    main()
