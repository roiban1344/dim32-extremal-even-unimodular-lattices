/* Candidate for P T B^t = H in dimensions 19 and 20.
   Modular solves only generate a candidate. Acceptance requires three
   exact integer identities. A miss always sends the caller to #68. */
#include <stdint.h>

enum { MAX = 20, Q = 65521 };
typedef int64_t mat[MAX][MAX];

static int64_t residue(int64_t x) {
    int64_t r = x % Q;
    return r < 0 ? r + Q : r;
}

static int64_t reciprocal(int64_t a) {
    int64_t b = 1;
    for (int s = Q - 2; s; s >>= 1) {
        if (s & 1) b = b * a % Q;
        a = a * a % Q;
    }
    return b;
}

/* x <- a^(-1) x mod Q. Entries are in [0,Q) at row boundaries. */
static int solve(int n, mat a, mat x) {
    for (int k = 0; k < n; ++k) {
        int p = k;
        while (p < n && !a[p][k]) ++p;
        if (p == n) return 0;
        if (p != k) {
            for (int j = 0; j < n; ++j) {
                int64_t z = a[k][j]; a[k][j] = a[p][j]; a[p][j] = z;
                z = x[k][j]; x[k][j] = x[p][j]; x[p][j] = z;
            }
        }
        int64_t inv = reciprocal(a[k][k]);
        for (int j = 0; j < n; ++j) {
            a[k][j] = a[k][j] * inv % Q;
            x[k][j] = x[k][j] * inv % Q;
        }
        for (int i = 0; i < n; ++i) if (i != k && a[i][k]) {
            int64_t m = Q - a[i][k];
            for (int j = 0; j < n; ++j) {
                a[i][j] = (a[i][j] + m * a[k][j]) % Q;
                x[i][j] = (x[i][j] + m * x[k][j]) % Q;
            }
        }
    }
    return 1;
}

static int64_t centered(int64_t v) {
    return v > Q / 2 ? v - Q : v;
}

/* Row-major inputs and output, each n x n. Output valid on success only. */
int half32_solve(int n, const int64_t *p, const int64_t *h, const int64_t *b,
                 const int64_t *gc, int64_t *t) {
    if ((n != 19 && n != 20) || !p || !h || !b || !gc || !t) return 0;
    mat a, x, y, pt;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        int s = i*n+j;
        if (p[s] < -(1LL<<30) || p[s] > (1LL<<30)) return 0;
        a[i][j] = residue(p[s]);
        x[i][j] = residue(h[s]);
    }
    if (!solve(n, a, x)) return 0;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        if (b[i*n+j] < -2048 || b[i*n+j] > 2048) return 0;
        a[i][j] = residue(b[i*n+j]);
        y[i][j] = x[j][i];
    }
    if (!solve(n, a, y)) return 0;
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        a[i][j] = y[j][i];
        x[i][j] = (i == j);
        int64_t v = centered(a[i][j]);
        if (v < -2048 || v > 2048) return 0;
        t[i*n+j] = v;
    }
    if (!solve(n, a, x)) return 0;
    /* Check T X = I over Z, certifying det(T) = +/-1 without PARI. */
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        int64_t u = 0, v = 0;
        for (int k = 0; k < n; ++k) {
            u += t[i*n+k] * centered(x[k][j]);
            v += p[i*n+k] * t[k*n+j];
        }
        if (u != (i == j)) return 0;
        pt[i][j] = v;
    }
    /* Every partial sum is bounded by 20^2 * 2^30 * 2048^2 < 2^61. */
    for (int i = 0; i < n; ++i) for (int j = 0; j < n; ++j) {
        int64_t v = 0, w = 0;
        for (int k = 0; k < n; ++k) {
            v += t[k*n+i] * pt[k][j];
            w += pt[i][k] * b[j*n+k];
        }
        if (v != gc[i*n+j] || w != h[i*n+j]) return 0;
    }
    return 1;
}
