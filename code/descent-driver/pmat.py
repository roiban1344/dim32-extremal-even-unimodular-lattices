"""Column-built PARI matrices (see lab PR #64)."""
import cypari2
_pari = cypari2.Pari()


def pmat(m, n, entries, pari=None):
    """PARI matrix from a row-major flat list, built column by column: pari.matrix(m, n, entries) leaves its
    entries on the PARI heap (lab PR #64: ~130 MiB per 2,048 frames, the drive3 worker growth)."""
    P = pari or _pari
    if m == 0 or n == 0:
        return P.matrix(m, n, [])
    return P.Mat([P.Col(entries[j::n]) for j in range(n)])
