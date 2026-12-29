/* extremal: check 1 of the kit in C, the same algorithm as check_rows.py (bareiss, has_short_vector), for speed.

   Build:   cc -O3 -march=native -o extremal extremal.c -lm
   Run:     extremal [-l] < GRAMS
   Input:   Gram matrices, each as 1024 integers (32 rows of 32), or with -l as the 528 integers of the lower
            triangle row by row (gram_lower of a row of the list), separated by white space.
   Output:  one line per matrix: "ok" (positive definite, det 1, no nonzero x with x^T G x <= 2),
            "not positive definite", "det <minor>", "norm 2" (a nonzero x with x^T G x <= 2), or
            "overflow" when an intermediate value does not fit in 64 bits (then use check_rows.py for that matrix).

   All arithmetic is in 64-bit integers with overflow checks; there is no floating point except a first guess of an
   integer square root, which is then corrected exactly.

   Method. Fraction-free (Bareiss) elimination gives the leading principal minors D_0, ..., D_31 (Sylvester's
   criterion: G is positive definite iff all are positive; D_31 = det G) and an upper triangular U with U_ii = D_i
   such that x^T G x = sum_i y_i^2 / (D_(i-1) D_i), y_i = (U x)_i, D_(-1) = 1. The tail E_i = D_(i-1) sum_(j>=i)
   y_j^2 / (D_(j-1) D_j) is the integer x^T M_i x for the Bareiss matrix M_i of stage i, and
   D_i E_i = y_i^2 + D_(i-1) E_(i+1), E_32 = 0. So the Fincke-Pohst condition "the tail from i on is <= 2" reads
   y_i^2 <= D_(i-1) (2 D_i - E_(i+1)), in integers. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>

#define N 32
typedef int64_t i64;

static i64 U[N][N], D[N], x[N];
static int over;

static i64 mul(i64 a, i64 b) { i64 r; if (__builtin_mul_overflow(a, b, &r)) over = 1; return r; }
static i64 add(i64 a, i64 b) { i64 r; if (__builtin_add_overflow(a, b, &r)) over = 1; return r; }
static i64 sub(i64 a, i64 b) { i64 r; if (__builtin_sub_overflow(a, b, &r)) over = 1; return r; }
/* Partial sums of Schnorr and Euchner: sig[i][j] = sum_(k >= j) U[i][k] x[k]. Row i is correct for the indices
   above pend[i]; entering level i brings it up to date and passes the pending indices on to row i - 1. */
static i64 sig[N][N + 1];
static int pend[N];

/* exact division by D[i] without a division instruction: D[i] = 2^SH[i] * odd, INV[i] the inverse of the odd part
   modulo 2^64; the quotient is checked by multiplying back */
static int SH[N];
static uint64_t INV[N];

static int exact_div(int i, i64 t, i64 *q) {
  uint64_t u = (uint64_t)t;
  if (u & ((1ULL << SH[i]) - 1)) return 0;
  i64 c = (i64)(((uint64_t)(t >> SH[i])) * INV[i]);   /* arithmetic shift, then the odd part */
  i64 back;
  if (__builtin_mul_overflow(c, D[i], &back) || back != t) return 0;
  *q = c;
  return 1;
}

/* the integers v with (D v + s)^2 <= cap, cap >= 0: a first guess in floating point, then corrected exactly */
static double RD[N];                     /* 1 / D[i] */
static int range(int i, i64 s, i64 cap, i64 *lo, i64 *hi) {
  i64 Dv = D[i];
  double r = sqrt((double)cap), l = ceil((-r - (double)s) * RD[i]), h = floor((r - (double)s) * RD[i]);
  if (!(fabs(l) < 1e15 && fabs(h) < 1e15)) { over = 1; return 0; }
  i64 a = (i64)l, b = (i64)h;
#define FITS(v) ({ i64 y_ = add(mul(Dv, (v)), s); !over && mul(y_, y_) <= cap && !over; })
  while (FITS(a - 1)) a--;
  while (a <= b + 1 && !FITS(a)) { if (over) return 0; a++; }
  while (FITS(b + 1)) b++;
  while (b >= a && !FITS(b)) { if (over) return 0; b--; }
#undef FITS
  *lo = a; *hi = b;
  return !over;
}

/* whether a nonzero x with x_j fixed for j > i has a tail <= 2; E = E_(i+1); zero: x_j = 0 for all j > i.
   At level 0 no further step is needed: an admissible x_0 exists iff its interval is not empty (and contains a
   positive value when x is zero above). */
static int descend(int i, i64 E, int zero) {
  for (int j = pend[i]; j > i; j--) sig[i][j] = add(sig[i][j + 1], mul(U[i][j], x[j]));
  if (i > 0 && pend[i - 1] < pend[i]) pend[i - 1] = pend[i];
  pend[i] = i;
  i64 Di = D[i], Dm = i ? D[i - 1] : 1, s = sig[i][i + 1];
  i64 cap = mul(Dm, sub(mul(2, Di), E)), lo, hi;
  if (over || !range(i, s, cap, &lo, &hi)) { over = 1; return 0; }
  if (zero && lo < 0) lo = 0;            /* one of x, -x is enough */
  if (i == 0) {
    if (zero && lo == 0) lo = 1;         /* x = 0 is not a solution */
    return lo <= hi;
  }
  for (i64 v = lo; v <= hi; v++) {
    x[i] = v;
    if (pend[i - 1] < i) pend[i - 1] = i;
    i64 y = add(mul(Di, v), s), t = add(mul(y, y), mul(Dm, E)), q;
    if (over) return 0;
    if (!exact_div(i, t, &q)) { over = 1; return 0; }  /* cannot happen: E_i is an integer */
    if (descend(i - 1, q, zero && v == 0)) return 1;
  }
  x[i] = 0;
  if (pend[i - 1] < i) pend[i - 1] = i;
  return 0;
}

static int found_short(void) {
  for (int i = 0; i < N; i++) {
    uint64_t o = (uint64_t)D[i];
    SH[i] = __builtin_ctzll(o);
    o >>= SH[i];
    uint64_t v = o;                      /* Newton: v = o^-1 mod 2^64 (o v = 1 mod 8 to start) */
    for (int k = 0; k < 6; k++) v *= 2 - o * v;
    INV[i] = v;
    RD[i] = 1.0 / (double)D[i];
    x[i] = 0;
    pend[i] = N - 1;
    for (int j = 0; j <= N; j++) sig[i][j] = 0;
  }
  return descend(N - 1, 0, 1);
}

static const char *check(i64 G[N][N]) {
  static i64 M[N][N];
  static char buf[64];
  over = 0;
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) M[i][j] = G[i][j];
  i64 prev = 1;
  for (int k = 0; k < N; k++) {
    i64 p = M[k][k];
    if (p <= 0) return "not positive definite";
    for (int j = 0; j < N; j++) U[k][j] = j < k ? 0 : M[k][j];
    D[k] = p;
    for (int i = k + 1; i < N; i++)
      for (int j = k + 1; j < N; j++) {
        i64 t = sub(mul(M[i][j], p), mul(M[i][k], M[k][j]));
        if (over) return "overflow";
        M[i][j] = t / prev;              /* exact (Sylvester's identity) */
      }
    prev = p;
  }
  if (D[N - 1] != 1) { snprintf(buf, sizeof buf, "det %lld", (long long)D[N - 1]); return buf; }
  int found = found_short();
  if (over) return "overflow";
  return found ? "norm 2" : "ok";
}

int main(int argc, char **argv) {
  int lower = argc > 1 && argv[1][0] == '-' && argv[1][1] == 'l';   /* -l: the 528 entries of the lower triangle */
  i64 G[N][N];
  for (;;) {
    for (int i = 0; i < N; i++)
      for (int j = 0; j < (lower ? i + 1 : N); j++) {
        long long v;
        if (scanf("%lld", &v) != 1) {
          if (i || j) { fprintf(stderr, "extremal: incomplete matrix\n"); return 2; }
          return 0;
        }
        G[i][j] = v;
        if (lower) G[j][i] = v;
      }
    puts(check(G));
    fflush(stdout);
  }
}
