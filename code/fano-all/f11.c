/* frames: the frame distribution a_1, ..., a_(k_max) of an extremal even unimodular lattice of dimension 32.

   Build:   cc -O3 -march=native -fopenmp -o frames frames.c -lm      (OpenMP is optional: drop -fopenmp)
   Run:     frames [THREADS] < GRAMS
   Input:   one or more Gram matrices, each as 1024 integers (32 rows of 32), separated by white space.
   Output:  one line per matrix: {"n4":<number of vectors of norm 4>/2,"a":[a_1,...,a_(k_max)]}
            or {"error":"..."} when the matrix is not that of an extremal lattice.

   Method. Let v be a vector of norm 8 in L. The other vectors of norm 8 in v + 2L are -v and vectors orthogonal to v,
   so a class c of L/2L holds k pairs +-v_1, ..., +-v_k of orthogonal vectors of norm 8. For i < j the vectors
   x = (v_i + v_j)/2 and y = (v_i - v_j)/2 lie in L, have norm 4, are orthogonal and satisfy x + y = v_i, so
   x + y is in c. Conversely, if x and y are orthogonal vectors of norm 4, x + y has norm 8. Taking x and y up to
   sign, the unordered pairs {+-x, +-y} of orthogonal vectors of norm 4 with x + y in c are in bijection with the
   pairs {i, j}: there are exactly k(k-1)/2 of them. So the program lists the 73,440 vectors of norm 4 up to sign,
   counts, for every class c, the orthogonal pairs {x, y} with x + y in c (the class of x + y is the bitwise XOR of
   the coordinate parities of x and y), and sets a_k (k >= 2) to the number of classes with count k(k-1)/2.
   Then a_1 = 2,422,418,400 - sum_(k >= 2) k a_k, where 2,422,418,400 is half the number of vectors of norm 8
   (the coefficient of q^4 in the theta series, the same for all extremal lattices of dimension 32).

   Orthogonality is tested with the exact integer inner product x^T G y. The 2^32 classes are handled in 2^PL
   passes of 2^(32-PL) counters each, so the memory stays small (2 MB per thread for PL = 12). */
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

static uint32_t found[8]; static int nfound;
static int run(int threads) {
  nfound = 0;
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
#pragma omp parallel num_threads(threads)
  {
    uint16_t *T = calloc((size_t)1 << LOW, sizeof(uint16_t));
    uint32_t *list = NULL;                     /* the classes of x + y in this pass, one entry per orthogonal pair */
    long listcap = 0;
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
          }
          uint32_t ms = MASK[s];
          for (long u = 0; u < len; u++) {     /* keep the orthogonal y, without branches */
            list[nl] = (ms ^ MASK[from + u]) & ((1u << LOW) - 1);
            nl += ip[u] == 0;
          }
        }
      }
      for (long u = 0; u < nl; u++) T[list[u]]++;
      for (long u = 0; u < nl; u++) {          /* each class once: its counter is reset after the first visit */
        uint32_t c = list[u];
        h[KIND[T[c]]]++;
        if (KIND[T[c]] == 11) {
#pragma omp critical
          { /* keep the 8 smallest class numbers, so that the output does not depend on the threads */
            uint32_t v = ((uint32_t)p << LOW) | c;
            if (nfound < 8) found[nfound++] = v;
            else {
              int im = 0;
              for (int i = 1; i < 8; i++) if (found[i] > found[im]) im = i;
              if (v < found[im]) found[im] = v;
            }
          }
        }
        T[c] = 0;
      }
    }
#pragma omp critical
    {
      for (int k = 2; k <= KMAX; k++) a[k] += h[k];
      bad += h[KMAX + 1];
    }
    free(T);
    free(list);
    free(ip);
  }
  free(m); free(start); free(fill); free(order); free(XT);
  if (bad) { printf("{\"error\":\"a count is not of the form k(k-1)/2\",\"classes\":%ld}\n", bad); return 1; }
  long long rest = NORM8_PAIRS;
  int kmax = 1;
  for (int k = 2; k <= KMAX; k++) { rest -= (long long)k * a[k]; if (a[k]) kmax = k; }
  a[1] = rest;
  if (rest < 0) { printf("{\"error\":\"more frame vectors than vectors of norm 8\"}\n"); return 1; }
  printf("{\"n4\":%ld,\"a\":[", n);
  for (int k = 1; k <= kmax; k++) printf("%s%lld", k > 1 ? "," : "", a[k]);
  for (int i = 1; i < nfound; i++)            /* in increasing order */
    for (int j = i; j > 0 && found[j - 1] > found[j]; j--) { uint32_t t = found[j]; found[j] = found[j - 1]; found[j - 1] = t; }
  printf("],\"c11\":[");
  for (int i = 0; i < nfound; i++) printf("%s%u", i ? "," : "", found[i]);
  printf("]}\n");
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
