"""Tables for k=12 glue-orbit enumeration (orb12.c) of one complement class C (rank 20, A_C = (Z/4)^2 x F2^10).
python3 tables12.py GRAM_JSON OUTDIR. Writes qC.bin, mC.bin (int16), GC.npy, for each O(C)-orbit representative t of
{t in 2A_C : q(t)=0, minnorm(t)>=8}: cand_<t>.bin, gperm_<t>.bin (Stab(t) acting on candidates, as in grp12.py),
usub.npy (U = the t's and all candidates), hrep.npz (for each t of an orbit, one g in O(C) with g(t)=t0, as a perm of U),
and info.json (order, H, t orbits, inv)."""
import hashlib, json, os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from disc import Disc, pari, M
from pmat import pmat
import frames


def tables(GC, out):
    os.makedirs(out, exist_ok=True)
    GC = np.asarray(GC, dtype=np.int64); n = len(GC); assert n == 20
    DC = Disc(GC.tolist()); assert list(DC.d) == [4, 4] + [2] * 10, DC.d
    widths = [int(x).bit_length() - 1 for x in DC.d]; nb = sum(widths); H = 0; pos = nb
    for w in widths:
        pos -= w; H |= 1 << (pos + w - 1)
    add = lambda x, y: ((x & ~H) + (y & ~H)) ^ ((x ^ y) & H)
    qC = np.array([DC.qden(DC.unindex(i)) for i in range(DC.N)], dtype=np.int16)
    mC = DC.minnorms(4); mC = np.where(mC < 0, 999, mC).astype(np.int16)
    qC.tofile(os.path.join(out, 'qC.bin')); mC.tofile(os.path.join(out, 'mC.bin')); np.save(os.path.join(out, 'GC.npy'), GC)
    A = pari.qfauto(M(GC.tolist())); order = int(A[0])
    def perm_of(gm):
        Pm = pmat(n, n, [int(gm[i, j]) for i in range(n) for j in range(n)], pari); Pit = pari.mattranspose(Pm ** -1)
        Pit = np.array([[int(Pit[i, j]) for j in range(n)] for i in range(n)], dtype=object)
        imgs = [DC.index(DC.coords(Pit.dot(DC.W[:, k]).tolist())) for k in range(len(DC.d))]
        o = np.zeros(DC.N, dtype=np.int64)
        for r in range(DC.N):
            a = DC.unindex(r); x = 0
            for k, ak in enumerate(a):
                for _ in range(ak):
                    x = add(x, imgs[k])
            o[r] = x
        return o
    P = [perm_of(gm) for gm in A[1]]
    two = np.array([add(x, x) for x in range(DC.N)])
    ts = sorted({int(t) for t in two if t and qC[t] == 0 and mC[t] >= 8})
    cands = {t: [c for c in range(DC.N) if two[c] == t and qC[c] == 6 and mC[c] >= 14 and c < add(c, t)] for t in ts}
    U = sorted(set(ts) | {c for v in cands.values() for c in v} | {add(c, t) for t, v in cands.items() for c in v})
    ui = {u: i for i, u in enumerate(U)}
    gens = [np.array([ui[int(p[u])] for u in U], dtype=np.uint16) for p in P]
    if order * len(U) * 2 > int(os.environ.get('TABLES12_FULL_MAX', 4 << 30)):
        return tables_schreier(GC, out, order, H, ts, cands, U, ui, gens, mC, add)
    # closure: elements in one preallocated array, membership by a 16-byte digest (a dict of bytes keys plus the
    # arrays took >14 GB for |O(C)| = 589,824)
    Gs = np.empty((order, len(U)), dtype=np.uint16); Gs[0] = np.arange(len(U), dtype=np.uint16); ng = 1
    seenk = {hashlib.blake2b(Gs[0].tobytes(), digest_size=16).digest()}; lo = 0
    while lo < ng:
        hi = ng
        for i in range(lo, hi):
            for p in gens:
                x = p[Gs[i]]; k = hashlib.blake2b(x.tobytes(), digest_size=16).digest()
                if k not in seenk:
                    seenk.add(k); Gs[ng] = x; ng += 1
        lo = hi
    Gs = Gs[:ng]; del seenk
    assert order % len(Gs) == 0, (order, len(Gs))
    Ua = np.array(U)
    orb = []; seen = set()
    for t in ts:
        if t in seen:
            continue
        o = {int(Ua[g[ui[t]]]) for g in Gs}; seen |= o; orb.append((t, len(o)))
    meta = {}
    for t, _ in orb:
        cand = cands[t]; pos_ = {c: i for i, c in enumerate(cand)}
        nrm = lambda x: min(x, add(x, t))
        st = Gs[Gs[:, ui[t]] == ui[t]]
        # Stab(t) on candidates, as a uint16 array (a set of int tuples took ~10 GB for |Stab| ~ 3e5)
        lut = np.full(int(Ua.max()) + 1, -1, dtype=np.int64)
        for c in cand:
            lut[c] = pos_[c]; lut[add(c, t)] = pos_[c]
        ci = np.array([ui[c] for c in cand]); perms = np.zeros((0, len(cand)), dtype=np.uint16)
        for a in range(0, len(st), 16384):
            P = lut[Ua[st[a:a + 16384][:, ci]]]; assert (P >= 0).all()
            perms = np.unique(np.vstack([perms, P.astype(np.uint16)]), axis=0)
        np.array(cand, dtype=np.int32).tofile(os.path.join(out, f'cand_{t}.bin'))
        perms.tofile(os.path.join(out, f'gperm_{t}.bin'))
        meta[t] = dict(nc=len(cand), ng=len(perms))
    np.save(os.path.join(out, 'usub.npy'), Ua.astype(np.int32))
    hrep(Gs, Ua, [t for t, _ in orb], out)
    tmax = [t for t, _ in orb if mC[t] > 8]   # only these t give maximal 12-frames (k=12 stratum)
    info = dict(tmax=tmax, order=order, nsub=len(Gs), H=H, orbits=orb, meta=meta, inv=frames.comp_inv(GC))
    json.dump(info, open(os.path.join(out, 'info.json'), 'w')); return info


def tables_schreier(GC, out, order, H, ts, cands, U, ui, gens, mC, add):
    """Same tables without storing the group (which would take order*|U|*2 bytes, up to 177 GB): t orbits with a
    transversal, Stab(t0) generated by Schreier generators, and its image on the candidate classes closed by search.
    gperm_<t0>.bin is the same set of rows (np.unique), so the canonical keys and orb12 are unchanged. hrep holds the
    inverse transversal element instead of the first group element found: any g with g(t) = t0 gives the same key.
    nsub (the order of the group's image on U) is not computed here and is written as null."""
    Ua = np.array(U); nU = len(U); idx = np.arange(nU, dtype=np.uint16)
    inv = lambda g: np.argsort(g).astype(np.uint16)
    orb = []; seen = set(); meta = {}; Hr = {}
    for t0 in ts:
        if t0 in seen:
            continue
        i0 = ui[t0]; tr = {i0: idx}; q = [i0]
        while q:                                   # orbit of t0 with u_o (u_o(t0) = o)
            nq = []
            for o in q:
                for p in gens:
                    j = int(p[o])
                    if j not in tr:
                        tr[j] = p[tr[o]]; nq.append(j)
            q = nq
        o_ts = sorted(int(Ua[j]) for j in tr); seen |= set(o_ts); orb.append((t0, len(tr)))
        for j, u in tr.items():
            Hr['%d>%d' % (int(Ua[j]), t0)] = inv(u)
        cand = cands[t0]; pos_ = {c: i for i, c in enumerate(cand)}
        lut = np.full(int(Ua.max()) + 1, -1, dtype=np.int64)
        for c in cand:
            lut[c] = pos_[c]; lut[add(c, t0)] = pos_[c]
        ci = np.array([ui[c] for c in cand])
        sg = {}
        for o, u in tr.items():                     # Schreier generators u_{p(o)}^-1 p u_o fix t0
            for p in gens:
                s_ = inv(tr[int(p[o])])[p[u]]; assert s_[i0] == i0
                r = lut[Ua[s_[ci]]]; assert (r >= 0).all(); r = r.astype(np.uint16); sg[r.tobytes()] = r
        sg = list(sg.values()); nc = len(cand)
        # close the image of Stab(t0) on the candidate classes: rows in a growing array, membership by a 16-byte digest
        el = np.empty((1 << 16, nc), dtype=np.uint16); el[0] = np.arange(nc, dtype=np.uint16); ne = 1
        dig = {hashlib.blake2b(el[0].tobytes(), digest_size=16).digest()}; lo = 0
        while lo < ne:
            hi = ne
            for i in range(lo, hi):
                x = el[i]
                for g in sg:
                    y = g[x]; k = hashlib.blake2b(y.tobytes(), digest_size=16).digest()
                    if k not in dig:
                        dig.add(k)
                        if ne == len(el):
                            el = np.resize(el, (2 * len(el), nc))
                        el[ne] = y; ne += 1
            lo = hi
        del dig
        el = el[:ne]; el = el[np.lexsort(el.T[::-1])]   # = np.unique(axis=0) on distinct rows, without its copies
        perms = el; del el
        np.array(cand, dtype=np.int32).tofile(os.path.join(out, f'cand_{t0}.bin'))
        perms.tofile(os.path.join(out, f'gperm_{t0}.bin'))
        meta[t0] = dict(nc=len(cand), ng=len(perms))
    np.save(os.path.join(out, 'usub.npy'), Ua.astype(np.int32))
    np.savez(os.path.join(out, 'hrep.npz'), **Hr)
    tmax = [t for t, _ in orb if mC[t] > 8]
    info = dict(tmax=tmax, order=order, nsub=None, H=H, orbits=orb, meta=meta, inv=frames.comp_inv(GC))
    json.dump(info, open(os.path.join(out, 'info.json'), 'w')); return info


def hrep(Gs, Ua, t0s, out):
    """one g with g(t) = t0 for every t in the orbit of each representative t0 (as perms of U): with Stab(t0)
    (gperm_<t0>.bin) this gives every g mapping t to t0, which is all the canonical key needs (no full group stored)"""
    ui = {int(u): i for i, u in enumerate(Ua)}; H = {}
    ts = sorted({int(Ua[g[ui[t0]]]) for t0 in t0s for g in Gs})       # all t in the orbits
    for t in ts:
        m = Ua[Gs[:, ui[t]]]
        for t0 in t0s:
            hit = np.nonzero(m == t0)[0]
            if len(hit):
                H['%d>%d' % (t, t0)] = Gs[hit[0]]
    np.savez(os.path.join(out, 'hrep.npz'), **H)


if __name__ == '__main__':
    print(tables(json.load(open(sys.argv[1])), sys.argv[2]))
