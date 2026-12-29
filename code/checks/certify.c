/* certify: a certificate that Aut L = {+-1} for an extremal even unimodular lattice of dimension 32 (prototype).

   Build:   cc -O3 -march=native -fopenmp -o certify certify.c -lm
   Run:     certify [THREADS] < GRAMS      (each Gram as 1024 integers)
   Output:  one JSON line per matrix: n4, a (as frames.c), lines (73,440), classes0 and classes1 (the number of
            different colours of the lines after the frame profile and after one refinement), connected, certified.

   The colour of a line +-v of norm 4. Colour 0: the profile (p_2, ..., p_32), p_k = the number of vectors w of norm 4
   orthogonal to v such that the class of v + w in L/2L holds exactly k orthogonal pairs of norm 8 (the frame
   distribution counted at v). Colour 1: colour 0 together with the multiset of (|v.w|, colour 0 of w) over all other
   lines +-w. Both are defined without a basis, so an isometry of L maps a line to a line of the same colour.

   Certificate. If all 73,440 lines have different colours, every g in Aut L fixes every line: g v = e_v v with
   e_v = +-1. If v.w != 0 then e_v e_w v.w = v.w, so e_v = e_w; when the graph on the lines with v.w != 0 is
   connected, e_v is one sign e for all v. The vectors of norm 4 span L (over Q), so g = e. Hence Aut L = {+-1}.
   Hashes (64-bit) stand for the colours: different hashes mean different colours, so a collision can only make the
   certificate fail, never succeed wrongly. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

#define N 32
#define PL 12
#define LOW (32 - PL)
#define NORM4 73440L          /* 146,880 / 2 */
#define NORM8_PAIRS 2422418400LL
#define KMAX 32

static long G[N][N];
static int16_t *X, *GX;       /* the vectors of norm 4 up to sign, and G times them */
static uint32_t *MASK;        /* coordinate parities */
static long nvec, cap;
static uint32_t *PROF;        /* PROF[s (KMAX + 1) + k]: the profile of line s */
static int KIND[1 << 16];     /* KIND[k(k-1)/2] = k for 2 <= k <= 32, KIND[0] = 0 (a class already counted), else KMAX + 1 */

static void add(const int *x) {
  if (nvec == cap) {
    cap = cap ? 2 * cap : 1 << 17;
    X = realloc(X, sizeof(int16_t) * N * cap);
    if (!X) { perror("realloc"); exit(2); }
  }
  for (int i = 0; i < N; i++) X[nvec * N + i] = (int16_t)x[i];
  nvec++;
}

static uint64_t mix(uint64_t z) {     /* splitmix64 finalizer */
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
  return z ^ (z >> 31);
}

static int cmp64(const void *p, const void *q) {
  uint64_t a = *(const uint64_t *)p, b = *(const uint64_t *)q;
  return a < b ? -1 : a > b;
}

static long distinct(const uint64_t *c, long n) {   /* the number of different values */
  uint64_t *d = malloc(sizeof(uint64_t) * n);
  memcpy(d, c, sizeof(uint64_t) * n);
  qsort(d, n, sizeof(uint64_t), cmp64);
  long k = n ? 1 : 0;
  for (long i = 1; i < n; i++) k += d[i] != d[i - 1];
  free(d);
  return k;
}

static long norm(const int *x) {
  long s = 0;
  for (int i = 0; i < N; i++) {
    long t = 0;
    for (int j = 0; j < N; j++) t += G[i][j] * x[j];
    s += t * x[i];
  }
  return s;
}

/* Fincke-Pohst: one of x, -x for every nonzero x with x^T G x <= bound (the last nonzero coordinate positive).
   Floating point is used only to bound the search; every norm is then computed exactly.
   Returns 1 as soon as a vector of norm below 4 is found, -1 if G is not positive definite, else 0. */
static long enumerate(long bound) {
  double q[N], mu[N][N], A[N][N];
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) A[i][j] = (double)G[i][j];
  for (int i = 0; i < N; i++) {               /* x^T G x = sum_i q_i (x_i + sum_(j>i) mu_ij x_j)^2 */
    if (A[i][i] <= 0) return -1;
    q[i] = A[i][i];
    for (int j = i + 1; j < N; j++) mu[i][j] = A[i][j] / A[i][i];
    for (int j = i + 1; j < N; j++)
      for (int k = i + 1; k < N; k++) A[j][k] -= mu[i][j] * A[i][k];
  }
  int x[N] = {0};
  double c[N], rest[N], hi[N];
  int zero[N];                                 /* all coordinates above i are 0 */
  double r = bound + 1e-6;
  int i = N - 1;
  c[i] = 0; rest[i] = r; zero[i] = 1;
  { double t = sqrt(rest[i] / q[i]); x[i] = 0; hi[i] = floor(t); }
  for (;;) {
    if (x[i] > hi[i]) {
      if (++i == N) break;
      x[i]++;
      continue;
    }
    double d = x[i] + c[i], left = rest[i] - q[i] * d * d;
    if (left < 0) { x[i]++; continue; }
    if (i == 0) {
      if (!(zero[0] && x[0] == 0)) {
        long n = norm(x);
        if (n > 0 && n < 4) return 1;            /* not extremal: no need to go on */
        else if (n == 4) add(x);
      }
      x[0]++;
      continue;
    }
    int z = zero[i] && x[i] == 0;
    i--;
    double s = 0;
    for (int j = i + 1; j < N; j++) s += mu[i][j] * x[j];
    c[i] = s; rest[i] = left; zero[i] = z;
    double t = sqrt(left / q[i]);
    hi[i] = floor(t - c[i]);
    x[i] = (int)ceil(-t - c[i]);
    if (z && x[i] < 0) x[i] = 0;               /* the first nonzero coordinate from the top is positive */
  }
  return 0;
}

static int run(int threads) {
  nvec = 0;
  long low = enumerate(4);
  if (low < 0) { printf("{\"error\":\"not positive definite\"}\n"); return 1; }
  if (low > 0) { printf("{\"error\":\"a vector of norm below 4\"}\n"); return 1; }
  if (nvec != NORM4) { printf("{\"error\":\"number of vectors of norm 4\",\"n4\":%ld}\n", nvec); return 1; }
  long n = nvec;
  GX = realloc(GX, sizeof(int16_t) * N * n);
  MASK = realloc(MASK, sizeof(uint32_t) * n);
  /* sort by the top PL bits of the mask */
  uint32_t *m = malloc(sizeof(uint32_t) * n);
  long *start = calloc((1 << PL) + 1, sizeof(long)), *fill = malloc(sizeof(long) << PL), *order = malloc(sizeof(long) * n);
  for (long v = 0; v < n; v++) {
    uint32_t b = 0;
    for (int i = 0; i < N; i++) if (X[v * N + i] & 1) b |= 1u << i;
    m[v] = b;
    start[(b >> LOW) + 1]++;
  }
  for (int g = 0; g < 1 << PL; g++) start[g + 1] += start[g];
  memcpy(fill, start, sizeof(long) << PL);
  for (long v = 0; v < n; v++) order[fill[m[v] >> LOW]++] = v;
  uint16_t *XT = malloc(sizeof(uint16_t) * N * n);   /* transposed: XT[i n + s] = coordinate i of vector s */
  for (long s = 0; s < n; s++) {
    long v = order[s];
    MASK[s] = m[v];
    for (int i = 0; i < N; i++) XT[(size_t)i * n + s] = (uint16_t)X[v * N + i];
    for (int i = 0; i < N; i++) {
      long t = 0;
      for (int j = 0; j < N; j++) t += G[i][j] * X[v * N + j];
      if (t < -32768 || t > 32767) { printf("{\"error\":\"entry out of range\"}\n"); return 1; }
      GX[s * N + i] = (int16_t)t;
    }
  }
  long long a[KMAX + 1] = {0};
  long bad = 0;
  PROF = realloc(PROF, sizeof(uint32_t) * n * (KMAX + 1));
  memset(PROF, 0, sizeof(uint32_t) * n * (KMAX + 1));
#pragma omp parallel num_threads(threads)
  {
    uint16_t *T = calloc((size_t)1 << LOW, sizeof(uint16_t));
    uint32_t *list = NULL;                     /* the classes of x + y in this pass, one entry per orthogonal pair */
    uint32_t *ps = NULL, *pt = NULL;           /* the two lines of each entry */
    long listcap = 0;
    uint32_t *prof = calloc((size_t)n * (KMAX + 1), sizeof(uint32_t));
    long long h[KMAX + 2] = {0};
    uint16_t *ip = malloc(sizeof(uint16_t) * n);
#pragma omp for schedule(dynamic, 1)
    for (int p = 0; p < 1 << PL; p++) {        /* the classes whose top PL bits are p */
      long nl = 0;
      for (int g = 0; g < 1 << PL; g++) {
        int f = g ^ p;
        if (f < g) continue;
        long t0 = start[f], t1 = start[f + 1];
        for (long s = start[g]; s < start[g + 1]; s++) {
          const int16_t *gx = GX + s * N;
          long from = (f == g) ? s + 1 : t0, len = t1 - from;
          if (len <= 0) continue;
          /* x^T G y for all y of bucket f at once. |x^T G y| <= 4, so arithmetic modulo 2^16 is exact. */
          memset(ip, 0, sizeof(uint16_t) * len);
          for (int i = 0; i < N; i++) {
            uint16_t w = (uint16_t)gx[i];
            const uint16_t *col = XT + (size_t)i * n + from;
            for (long u = 0; u < len; u++) ip[u] += w * col[u];
          }
          if (nl + len > listcap) {
            listcap = 2 * (nl + len);
            list = realloc(list, sizeof(uint32_t) * listcap);
            ps = realloc(ps, sizeof(uint32_t) * listcap);
            pt = realloc(pt, sizeof(uint32_t) * listcap);
          }
          uint32_t ms = MASK[s];
          for (long u = 0; u < len; u++) {     /* keep the orthogonal y, without branches */
            list[nl] = (ms ^ MASK[from + u]) & ((1u << LOW) - 1);
            ps[nl] = (uint32_t)s;
            pt[nl] = (uint32_t)(from + u);
            nl += ip[u] == 0;
          }
        }
      }
      for (long u = 0; u < nl; u++) T[list[u]]++;
      for (long u = 0; u < nl; u++) {          /* the profile: both lines of the pair see a class with k pairs */
        int k = KIND[T[list[u]]];
        if (k <= KMAX) { prof[(size_t)ps[u] * (KMAX + 1) + k]++; prof[(size_t)pt[u] * (KMAX + 1) + k]++; }
      }
      for (long u = 0; u < nl; u++) {          /* each class once: its counter is reset after the first visit */
        uint32_t c = list[u];
        h[KIND[T[c]]]++;
        T[c] = 0;
      }
    }
#pragma omp critical
    {
      for (int k = 2; k <= KMAX; k++) a[k] += h[k];
      bad += h[KMAX + 1];
      for (size_t q = 0; q < (size_t)n * (KMAX + 1); q++) PROF[q] += prof[q];
    }
    free(T);
    free(list);
    free(ps);
    free(pt);
    free(prof);
    free(ip);
  }
  /* colours */
  uint64_t *c0 = malloc(sizeof(uint64_t) * n), *c1 = calloc(n, sizeof(uint64_t));
  for (long v = 0; v < n; v++) {
    uint64_t hsh = 0x9e3779b97f4a7c15ULL;
    for (int k = 2; k <= KMAX; k++) hsh = mix(hsh ^ mix((uint64_t)PROF[(size_t)v * (KMAX + 1) + k] * 64 + k));
    c0[v] = hsh;
  }
  long classes0 = distinct(c0, n), classes1 = classes0;
  if (classes0 < n) {                          /* refine once: the multiset of (|v.w|, colour 0 of w) */
#pragma omp parallel num_threads(threads)
    {
      uint64_t *acc = calloc(n, sizeof(uint64_t));
      int16_t *ipv = malloc(sizeof(int16_t) * n);
#pragma omp for schedule(dynamic, 64)
      for (long s2 = 0; s2 < n; s2++) {
        const int16_t *gx = GX + s2 * N;
        long len = n - s2 - 1;
        memset(ipv, 0, sizeof(int16_t) * (len > 0 ? len : 1));
        for (int i = 0; i < N; i++) {
          uint16_t w = (uint16_t)gx[i];
          const uint16_t *col = XT + (size_t)i * n + s2 + 1;
          for (long u = 0; u < len; u++) ipv[u] = (int16_t)((uint16_t)ipv[u] + w * col[u]);
        }
        for (long u = 0; u < len; u++) {
          long t = s2 + 1 + u;
          uint64_t q = (uint64_t)(ipv[u] < 0 ? -ipv[u] : ipv[u]);
          acc[s2] += mix(c0[t] * 8 + q);
          acc[t] += mix(c0[s2] * 8 + q);
        }
      }
#pragma omp critical
      for (long v = 0; v < n; v++) c1[v] += acc[v];
      free(acc);
      free(ipv);
    }
    for (long v = 0; v < n; v++) c1[v] = mix(c0[v] ^ mix(c1[v]));
    classes1 = distinct(c1, n);
  }
  /* connectivity of the lines with v.w != 0, by union-find until one component is left */
  int *par = malloc(sizeof(int) * n);
  for (long v = 0; v < n; v++) par[v] = (int)v;
  long comps = n;
  int16_t *ipr = malloc(sizeof(int16_t) * n);
  for (long s2 = 0; s2 < n && comps > 1; s2++) {
    const int16_t *gx = GX + s2 * N;
    memset(ipr, 0, sizeof(int16_t) * n);
    for (int i = 0; i < N; i++) {
      uint16_t w = (uint16_t)gx[i];
      const uint16_t *col = XT + (size_t)i * n;
      for (long u = 0; u < n; u++) ipr[u] = (int16_t)((uint16_t)ipr[u] + w * col[u]);
    }
    for (long t = 0; t < n && comps > 1; t++)
      if (ipr[t] && t != s2) {
        int x1 = (int)s2, y1 = (int)t;
        while (par[x1] != x1) x1 = par[x1] = par[par[x1]];
        while (par[y1] != y1) y1 = par[y1] = par[par[y1]];
        if (x1 != y1) { par[x1] = y1; comps--; }
      }
  }
  free(par); free(ipr); free(c0); free(c1);
  free(m); free(start); free(fill); free(order); free(XT);
  if (bad) { printf("{\"error\":\"a count is not of the form k(k-1)/2\",\"classes\":%ld}\n", bad); return 1; }
  long long rest = NORM8_PAIRS;
  int kmax = 1;
  for (int k = 2; k <= KMAX; k++) { rest -= (long long)k * a[k]; if (a[k]) kmax = k; }
  a[1] = rest;
  if (rest < 0) { printf("{\"error\":\"more frame vectors than vectors of norm 8\"}\n"); return 1; }
  printf("{\"n4\":%ld,\"a\":[", n);
  for (int k = 1; k <= kmax; k++) printf("%s%lld", k > 1 ? "," : "", a[k]);
  printf("],\"lines\":%ld,\"classes0\":%ld,\"classes1\":%ld,\"connected\":%s,\"certified\":%s}\n", n, classes0,
         classes1, comps == 1 ? "true" : "false", (classes1 == n && comps == 1) ? "true" : "false");
  return 0;
}

int main(int argc, char **argv) {
  int threads = argc > 1 ? atoi(argv[1]) : 1, status = 0;
  for (int c = 1; c < 1 << 16; c++) KIND[c] = KMAX + 1;
  for (int k = 2; k <= KMAX; k++) KIND[k * (k - 1) / 2] = k;
  for (;;) {
    for (int i = 0; i < N; i++)
      for (int j = 0; j < N; j++)
        if (scanf("%ld", &G[i][j]) != 1) {
          if (i == 0 && j == 0) return status;
          fprintf(stderr, "frames: incomplete matrix\n");
          return 2;
        }
    for (int i = 0; i < N; i++)
      for (int j = 0; j < i; j++)
        if (G[i][j] != G[j][i]) { printf("{\"error\":\"not symmetric\"}\n"); status = 1; goto next; }
    status |= run(threads);
    fflush(stdout);
  next:;
  }
}
