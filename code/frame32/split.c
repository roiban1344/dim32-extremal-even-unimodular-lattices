/* Given A (k by 32), return U = [X K], with A U = [I 0].
   Only the primitive, bounded case is handled. The caller has a PARI path. */
#include <stdint.h>
#include <stdlib.h>

enum { N = 32, MAXK = 13, LIMIT = 1 << 26 };

typedef struct {
    int64_t v[N];             /* a column of U */
    int64_t a[MAXK];          /* A times v */
} column;

static int64_t dot(const column *p, const column *q) {
    int64_t s = 0;
    for (int i = 0; i < N; ++i) s += p->v[i] * q->v[i];
    return s;
}

static int submul(column *p, const column *q, int64_t m) {
    if (llabs(m) > (1LL << 30)) return 0;
    for (int i = 0; i < N; ++i) {
        p->v[i] -= m * q->v[i];
        if (llabs(p->v[i]) > LIMIT) return 0;
    }
    for (int i = 0; i < MAXK; ++i) {
        p->a[i] -= m * q->a[i];
        if (llabs(p->a[i]) > LIMIT) return 0;
    }
    return 1;
}

/* Shorten columns by integral multiples of kernel columns. Each update
   strictly decreases the squared length. A pass limit only affects quality. */
static int shorten(column *c, int k) {
    for (int pass = 0; pass < 32; ++pass) {
        int changed = 0;
        for (int j = k; j < N; ++j) {
            int64_t b = dot(c+j,c+j);
            for (int i = 0; i < N; ++i) if (i != j) {
                int64_t s = dot(c+i,c+j);
                if (2*llabs(s) <= b) continue;
                int64_t m = (s + (s < 0 ? -b/2 : b/2)) / b;
                if (!submul(c+i,c+j,m)) return 0;
                changed = 1;
            }
        }
        if (!changed) break;
    }
    return 1;
}

int frame32_split(int k, const int64_t *a, int64_t *u) {
    if ((k != 12 && k != 13) || !a || !u) return 1;
    column c[N] = {0};
    for (int j = 0; j < N; ++j) {
        c[j].v[j] = 1;
        for (int i = 0; i < k; ++i) {
            int64_t t = a[i*N+j];
            if (t < -LIMIT || t > LIMIT) return 2;
            c[j].a[i] = t;
        }
    }
    for (int i = 0; i < k; ++i) {
        /* Earlier rows vanish on columns i..31. Pivot only within those. */
        for (;;) {
            int p = -1;
            int64_t best = LIMIT+1, shortest = INT64_MAX;
            for (int j = i; j < N; ++j) {
                int64_t t = llabs(c[j].a[i]);
                if (!t || t > best) continue;
                int64_t norm = dot(c+j,c+j);
                if (t < best || norm < shortest) {
                    p = j; best = t; shortest = norm;
                }
            }
            if (p < 0) return 3;
            column tmp = c[i]; c[i] = c[p]; c[p] = tmp;
            if (c[i].a[i] < 0) {
                for (int j = 0; j < N; ++j) c[i].v[j] = -c[i].v[j];
                for (int j = 0; j < k; ++j) c[i].a[j] = -c[i].a[j];
            }
            int remainder = 0;
            for (int j = best == 1 ? 0 : i+1; j < N; ++j) if (j != i) {
                int64_t m = c[j].a[i] / best;
                if (m && !submul(c+j,c+i,m)) return 2;
                if (c[j].a[i]) remainder = 1;
            }
            if (best == 1) break;
            if (!remainder) return 3;
        }
    }
    if (!shorten(c,k)) return 2;
    for (int j = 0; j < N; ++j)
        for (int i = 0; i < N; ++i) u[i*N+j] = c[j].v[i];
    return 0;
}
