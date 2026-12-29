/* framepairs: the frame distribution a_1, ..., a_(k_max) of an extremal even unimodular lattice of dimension 32,
   by counting pairs of minimal vectors in L/2L.

   Build:   cc -O3 -march=native -o framepairs framepairs.c -lm
   Input:   one Gram matrix per line: an identifier (no spaces), then the 528 entries of the lower triangle
            G[1,1], G[2,1], G[2,2], G[3,1], ..., G[32,32], separated by spaces.
   Output:  one line per matrix: <identifier> <n4> <a_1> <a_2> ... <a_(k_max)>, where n4 is the number of vectors of
            norm 4 up to sign, or <identifier> error <reason>.

   Method. Write m(x) in F_2^32 for the coordinate parities of x in L, so m(x) = m(y) if and only if x - y is in 2L.
   (1) Let c be a class of L/2L with q(c) = (v.v)/2 mod 2 = 0 (v any vector of c), and suppose c is not 0 and not the
       class of a vector of norm 4. The vectors of norm 8 in c form k orthogonal pairs +-v_1, ..., +-v_k (if v, w are
       in c and have norm 8, v - w and v + w are in 2L, so have norm 0 or at least 16, so v.w is 0 or +-8).
       The unordered pairs {+-x, +-y} of vectors of norm 4 with x.y even and m(x) xor m(y) = c are exactly the
       k(k-1)/2 pairs {(v_i + v_j)/2, (v_i - v_j)/2}: x.y is 0, +-1, +-2 (|x.y| <= 2 for x != +-y, as x -+ y has norm at
       least 4), x.y = +-2 would put x +- y, a vector of norm 4, in c, and x.y = 0 gives x + y of norm 8 in c with
       x = (v + w)/2, y = (v - w)/2 for v = x + y, w = x - y in c (w is +-v_j, j != i, as w is orthogonal to v).
       x.y odd gives q(c) = 1. So in such a class the number of pairs {x, y} in M = {m(x) : x of norm 4} with
       m(x) xor m(y) = c is k(k-1)/2: the pair parity x.y = b(m(x), m(y)) = q(c) - q(m(x)) - q(m(y)) = q(c) is even.
   (2) A class of a vector z of norm 4 holds no vector v of norm 8 (v - z and v + z in 2L would give v.z <= -2 and
       v.z >= 2), and q(c) = 1 classes hold no vector of norm 8.
   So a_k (k >= 2) is the number of classes c with q(c) = 0, c not 0 and not in M, at which exactly k(k-1)/2 pairs of
   M meet, and a_1 = 2,422,418,400 - sum_(k >= 2) k a_k, with 2,422,418,400 half the number of vectors of norm 8 (the
   coefficient of q^4 in the theta series, the same for all extremal lattices of dimension 32). No vector of norm 8 and
   no inner product other than the 73,440 norms is needed. The 73,440 masks must be distinct (vectors of norm 4 are
   different mod 2L up to sign); the program checks it.

   Counting. The masks are written in a symplectic basis of (L/2L, b), so q(c) is a sum over the 16 coordinate pairs
   and splits as q_hi(top bits) + q_lo(low bits). The 2^32 classes are taken in 2^H buckets of 2^LB classes (the top
   H bits), and the masks are sorted by their top bits, so the pairs with xor in bucket t are those between the groups
   g and g xor t. Counters are 8 bits: the values k(k-1)/2 mod 256 for 2 <= k <= 32 are different and not 0, and every
   other value at a class with q = 0 is reported as an error.

   The vectors of norm 4 are found by Fincke-Pohst in floating point with a margin; every vector found is checked with
   the exact integer norm, and their number must be 73,440 (half of 146,880, the coefficient of q^2 of the theta
   series). A vector of norm less than 4 is an error. */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static double T_ENUM,T_PAIR,T_HIST;
#ifdef __AVX512BW__
#include <immintrin.h>
#endif

#define N 32
#define NV 73440
#define NORM8_PAIRS 2422418400LL
#ifndef LB
#define LB 20                       /* low bits of a bucket; even, so the symplectic pairs do not straddle */
#endif
#define H (32 - LB)
#define NB (1u << H)
#define NL (1u << LB)

static long G[N][N];
static uint32_t MASK[NV + 64];
static int nvec, overflow, small;
static int KOF[256];                /* KOF[k(k-1)/2 mod 256] = k, 0 for 0, -1 otherwise */

/* ---------- enumeration of the vectors of norm 4 up to sign ---------- */
static double Q[N], MU[N][N];

static int exact_norm(const int *x) {
  long s = 0;
  for (int i = 0; i < N; i++) {
    if (!x[i]) continue;
    long t = G[i][i] * x[i];
    for (int j = 0; j < i; j++) t += 2 * G[i][j] * x[j];
    s += t * x[i];
  }
  return (int)s;
}

static int enumerate(void) {
  double A[N][N];
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) A[i][j] = (double)G[i][j];
  for (int i = 0; i < N; i++) {     /* x^T G x = sum_i Q_i (x_i + sum_(j>i) MU_ij x_j)^2 */
    if (A[i][i] <= 1e-9) return -1;
    Q[i] = A[i][i];
    for (int j = i + 1; j < N; j++) MU[i][j] = A[i][j] / A[i][i];
    for (int j = i + 1; j < N; j++)
      for (int k = j; k < N; k++) { A[j][k] -= MU[i][j] * A[i][k]; A[k][j] = A[j][k]; }
  }
  /* SIG[i][j] = sum_(l >= j) MU[i][l] x_l (j > i); the centre of level i is -SIG[i][i+1]. RR[i]: the highest level
     whose x changed since row i of SIG was brought up to date. */
  static double SIG[N + 1][N + 1];
  int RR[N + 1];
  const double bound = 4.0 + 1e-6;
  int x[N], hi[N];
  double rest[N + 1], ctr[N];
  int zero[N + 1];
  nvec = overflow = small = 0;
  for (int i = 0; i <= N; i++) { RR[i] = N - 1; for (int j = 0; j <= N; j++) SIG[i][j] = 0; }
  for (int i = 0; i < N; i++) x[i] = 0;
  int i = N - 1;
  rest[N] = bound; zero[N] = 1;
  for (;;) {
    /* start level i */
    {
      int r = RR[i];
      for (int j = r; j > i; j--) SIG[i][j] = SIG[i][j + 1] + MU[i][j] * x[j];
      if (i > 0 && RR[i - 1] < r) RR[i - 1] = r;   /* row i - 1 is stale from r on as well */
      RR[i] = i;
    }
    double c = -SIG[i][i + 1];
    ctr[i] = c;
    double r = rest[i + 1] / Q[i];
    double w = r > 0 ? sqrt(r) : 0;
    int lo = (int)ceil(c - w - 1e-9), h = (int)floor(c + w + 1e-9);
    if (zero[i + 1] && lo < 0) lo = 0;
    if (i == 0 && zero[1] && lo == 0) lo = 1;
    if (lo > h) goto up;
    x[i] = lo; hi[i] = h;
    if (i > 0 && RR[i - 1] < i) RR[i - 1] = i;
  descend:
    {
      double d = x[i] - ctr[i];
      rest[i] = rest[i + 1] - Q[i] * d * d;
      zero[i] = zero[i + 1] && x[i] == 0;
      if (rest[i] < -1e-6) goto next;
      if (i > 0) { i--; continue; }
      int n = exact_norm(x);
      if (n < 4) { small++; goto next; }
      if (n == 4) {
        if (nvec >= NV) { overflow = 1; return 0; }
        uint32_t m = 0;
        for (int j = 0; j < N; j++) m |= (uint32_t)(x[j] & 1) << j;
        MASK[nvec++] = m;
      }
    }
  next:
    if (x[i] < hi[i]) { x[i]++; if (i > 0 && RR[i - 1] < i) RR[i - 1] = i; goto descend; }
  up:
    x[i] = 0;                       /* levels below the current one hold 0 when they are entered again */
    if (i > 0 && RR[i - 1] < i) RR[i - 1] = i;
    i++;
    if (i >= N) break;
    goto next;
  }
  return 0;
}

/* ---------- symplectic basis of L/2L ---------- */
static uint32_t GB[N];              /* row i of G mod 2 */
static uint32_t gmul(uint32_t d) { uint32_t r = 0; while (d) { int j = __builtin_ctz(d); r ^= GB[j]; d &= d - 1; } return r; }
static int bform(uint32_t c, uint32_t d) { return __builtin_parity(c & gmul(d)); }
static int qform(uint32_t c) {      /* (v.v)/2 mod 2 for v the 0/1 vector c */
  long s = 0;
  for (int i = 0; i < N; i++) if (c >> i & 1) {
    s += G[i][i] / 2;
    for (int j = 0; j < i; j++) if (c >> j & 1) s += G[i][j];
  }
  return (int)(s & 1);
}

static uint32_t TROW[N];            /* new coordinate k of c = parity(c & TROW[k]) */
static int QA[16], QB[16];          /* q(e_p), q(f_p) */

static int symplectic(void) {
  for (int i = 0; i < N; i++) {
    uint32_t r = 0;
    for (int j = 0; j < N; j++) r |= (uint32_t)(G[i][j] & 1) << j;
    GB[i] = r;
  }
  uint32_t pool[N]; int np = N;
  for (int i = 0; i < N; i++) pool[i] = 1u << i;
  for (int p = 0; p < 16; p++) {
    uint32_t e = pool[0];
    int fi = -1;
    for (int j = 1; j < np; j++) if (bform(e, pool[j])) { fi = j; break; }
    if (fi < 0) return -1;          /* degenerate: det G is even */
    uint32_t f = pool[fi];
    pool[fi] = pool[--np]; pool[0] = pool[--np];
    for (int j = 0; j < np; j++) {
      uint32_t w = pool[j];
      if (bform(w, f)) w ^= e;
      if (bform(pool[j], e)) w ^= f;
      pool[j] = w;
    }
    TROW[2 * p] = gmul(f);
    TROW[2 * p + 1] = gmul(e);
    QA[p] = qform(e); QB[p] = qform(f);
  }
  return 0;
}

static uint32_t tmap(uint32_t c) {
  uint32_t r = 0;
  for (int k = 0; k < N; k++) r |= (uint32_t)__builtin_parity(c & TROW[k]) << k;
  return r;
}
static int qnew(uint32_t c, int p0, int p1) {   /* q in the new coordinates, pairs p0 <= p < p1 */
  int s = 0;
  for (int p = p0; p < p1; p++) {
    int a = c >> (2 * p) & 1, b = c >> (2 * p + 1) & 1;
    s ^= (a & QA[p]) ^ (b & QB[p]) ^ (a & b);
  }
  return s;
}

/* ---------- counting ---------- */
static uint32_t LO[NV + 64];
static uint32_t SW[NV + 64];        /* LO with the two bits of each symplectic pair swapped: b_lo(l, l') = parity(SW(l) & l') */        /* low bits of the transformed masks, sorted by top bits */
static uint32_t OFF[NB + 1];
#define EVCAP 8192
static uint32_t EV[EVCAP + 2048] __attribute__((aligned(64)));
static uint32_t nev;
static uint8_t CNT[NL] __attribute__((aligned(64)));
static uint64_t QLO[NL / 64];       /* bit l: q_lo(l) */
static uint8_t QHI[NB];

#define CNTCOPY_BYTE(v, b) ((uint8_t)_mm_cvtsi128_si32(_mm512_castsi512_si128(_mm512_permutexvar_epi8(_mm512_set1_epi8((char)(b)), (v)))))
static int count(long long *hist, long long *bad) {
  static uint32_t tm[NV];
  memset(OFF, 0, sizeof OFF);
  for (int i = 0; i < NV; i++) { tm[i] = tmap(MASK[i]); OFF[(tm[i] >> LB) + 1]++; }
  for (uint32_t g = 0; g < NB; g++) OFF[g + 1] += OFF[g];
  {
    static uint32_t pos[NB];
    memcpy(pos, OFF, sizeof(uint32_t) * NB);
    for (int i = 0; i < NV; i++) LO[pos[tm[i] >> LB]++] = tm[i] & (NL - 1);
    for (int i = 0; i < NV; i++) SW[i] = ((LO[i] & 0x55555555u) << 1) | ((LO[i] >> 1) & 0x55555555u);
  }
  memset(QLO, 0, sizeof QLO);
  for (uint32_t l = 0; l < NL; l++) if (qnew(l, 0, LB / 2)) QLO[l >> 6] |= 1ull << (l & 63);
  for (uint32_t t = 0; t < NB; t++) QHI[t] = (uint8_t)qnew(t << LB, LB / 2, 16);
  for (int v = 0; v < 33; v++) hist[v] = 0;
  *bad = 0;
  memset(CNT, 0, NL);
  for (uint32_t t = 0; t < NB; t++) {
    double ts = now();
    if (t == 0) {
      for (uint32_t g = 0; g < NB; g++)
        for (uint32_t i = OFF[g]; i < OFF[g + 1]; i++) {
          uint32_t a = LO[i];
          for (uint32_t j = i + 1; j < OFF[g + 1]; j++) if (!__builtin_parity(SW[i] & LO[j])) CNT[a ^ LO[j]]++;
        }
    } else {
      for (uint32_t g = 0; g < NB; g++) {
        uint32_t h = g ^ t;
        if (h < g) continue;
        uint32_t j0 = OFF[h], j1 = OFF[h + 1];
        if (j0 == j1) continue;
        uint32_t sh = ((h & 0x55555555u) << 1) | ((h >> 1) & 0x55555555u);
        uint32_t bhi = __builtin_parity(g & sh);     /* b_hi(g, h); the pair counts when b_lo = b_hi */
#if defined(__AVX512F__) && defined(__AVX512VPOPCNTDQ__) && !defined(NOFILTER) && defined(VECFILTER)
        for (uint32_t i = OFF[g]; i < OFF[g + 1]; i++) {
          __m512i va = _mm512_set1_epi32((int)LO[i]), vs = _mm512_set1_epi32((int)SW[i]);
          __m512i vb = _mm512_set1_epi32((int)bhi), one = _mm512_set1_epi32(1);
          for (uint32_t j = j0; j < j1; j += 16) {
            __mmask16 tail = j1 - j >= 16 ? 0xffff : (__mmask16)((1u << (j1 - j)) - 1);
            __m512i y = _mm512_maskz_loadu_epi32(tail, LO + j);
            __m512i p = _mm512_and_si512(_mm512_popcnt_epi32(_mm512_and_si512(y, vs)), one);
            __mmask16 k = _mm512_mask_cmpeq_epi32_mask(tail, p, vb);
            _mm512_storeu_si512((void *)(EV + nev), _mm512_maskz_compress_epi32(k, _mm512_xor_si512(y, va)));
            nev += __builtin_popcount(k);
          }
          if (nev >= EVCAP) { for (uint32_t e = 0; e < nev; e++) CNT[EV[e]]++; nev = 0; }
        }
#else
        for (uint32_t i = OFF[g]; i < OFF[g + 1]; i++) {
          uint32_t a = LO[i];
#ifdef NOFILTER
#ifdef UNROLL
          if (i + 3 < OFF[g + 1]) {
            uint32_t a1 = LO[i + 1], a2 = LO[i + 2], a3 = LO[i + 3];
            for (uint32_t j = j0; j < j1; j++) { uint32_t y = LO[j]; CNT[a ^ y]++; CNT[a1 ^ y]++; CNT[a2 ^ y]++; CNT[a3 ^ y]++; }
            i += 3;
            continue;
          }
#endif
          for (uint32_t j = j0; j < j1; j++) CNT[a ^ LO[j]]++;
#else
          uint32_t sa = SW[i];
          for (uint32_t j = j0; j < j1; j++) if (__builtin_parity(sa & LO[j]) == bhi) CNT[a ^ LO[j]]++;
#endif
        }
#endif
      }
    }
    for (uint32_t e = 0; e < nev; e++) CNT[EV[e]]++;
    nev = 0;
    double tp = now();
    for (uint32_t i = OFF[t]; i < OFF[t + 1]; i++) CNT[LO[i]] = 0;   /* the classes of vectors of norm 4 */
    uint64_t flip = QHI[t] ? ~0ull : 0;                               /* select q_lo(l) = q_hi(t) */
#ifdef __AVX512BW__
    const __m512i v1 = _mm512_set1_epi8(1), v3 = _mm512_set1_epi8(3), v6 = _mm512_set1_epi8(6),
                  v10 = _mm512_set1_epi8(10), v15 = _mm512_set1_epi8(15), v21 = _mm512_set1_epi8(21),
                  v28 = _mm512_set1_epi8(28);
    /* byte accumulators: lane-wise counts of the values 1, 3, 6, 10, 15 (k = 2..6), summed every 255 vectors */
    __m512i A2 = _mm512_setzero_si512(), A3 = A2, A4 = A2, A5 = A2, A6 = A2;
    const __m512i m1b = _mm512_set1_epi8(-1);
    long long hk[7] = {0};
    int run = 0;
    for (uint32_t w = 0; w < NL / 64; w++) {
      __m512i v = _mm512_load_si512((const void *)(CNT + 64 * w));
      uint64_t sel = ~(QLO[w] ^ flip);
      uint64_t nz = _mm512_mask_test_epi8_mask(sel, v, v);
      _mm512_store_si512((void *)(CNT + 64 * w), _mm512_setzero_si512());   /* clear for the next bucket */
      uint64_t m1 = _mm512_mask_cmpeq_epi8_mask(nz, v, v1), m3 = _mm512_mask_cmpeq_epi8_mask(nz, v, v3),
               m6 = _mm512_mask_cmpeq_epi8_mask(nz, v, v6), m10 = _mm512_mask_cmpeq_epi8_mask(nz, v, v10),
               m15 = _mm512_mask_cmpeq_epi8_mask(nz, v, v15);
      A2 = _mm512_mask_sub_epi8(A2, m1, A2, m1b); A3 = _mm512_mask_sub_epi8(A3, m3, A3, m1b);
      A4 = _mm512_mask_sub_epi8(A4, m6, A4, m1b); A5 = _mm512_mask_sub_epi8(A5, m10, A5, m1b);
      A6 = _mm512_mask_sub_epi8(A6, m15, A6, m1b);
      uint64_t rest = nz & ~(m1 | m3 | m6 | m10 | m15);
      while (rest) {
        int b = __builtin_ctzll(rest); rest &= rest - 1;
        int k = KOF[CNTCOPY_BYTE(v, b)];
        if (k >= 2) hist[k]++; else (*bad)++;
      }
      if (++run == 255 || w == NL / 64 - 1) {
        __m512i z = _mm512_setzero_si512();
        hk[2] += _mm512_reduce_add_epi64(_mm512_sad_epu8(A2, z)); hk[3] += _mm512_reduce_add_epi64(_mm512_sad_epu8(A3, z));
        hk[4] += _mm512_reduce_add_epi64(_mm512_sad_epu8(A4, z)); hk[5] += _mm512_reduce_add_epi64(_mm512_sad_epu8(A5, z));
        hk[6] += _mm512_reduce_add_epi64(_mm512_sad_epu8(A6, z));
        A2 = A3 = A4 = A5 = A6 = z; run = 0;
      }
    }
    T_PAIR += tp - ts; T_HIST += now() - tp;
    for (int k = 2; k <= 6; k++) hist[k] += hk[k];
#else
    for (uint32_t l = 0; l < NL; l++) {
      uint8_t cv = CNT[l];
      if (!cv) continue;
      CNT[l] = 0;
      if (((QLO[l >> 6] ^ flip) >> (l & 63)) & 1) continue;
      int k = KOF[cv];
      if (k >= 2) hist[k]++; else (*bad)++;
    }
#endif
  }
  return 0;
}

static int cmp(const void *a, const void *b) { uint32_t x = *(const uint32_t *)a, y = *(const uint32_t *)b; return x < y ? -1 : x > y; }

#ifdef WALSH
/* ---------- the Walsh variant ----------
   F(c) = sum over the 73,440 vectors x of norm 4 up to sign of (-1)^(x.v), v in c, depends only on c (x.v mod 2 is
   b(m(x), c)). If c holds k >= 1 pairs of vectors of norm 8, F(c) = 256 k - 288: for v of norm 8, (x.v) is in
   {0, +-1, ..., +-4}; the moments of degree 2, 4, 6 of the 146,880 vectors (a spherical 7-design, Venkov) give the
   numbers of x with each value in terms of n_4(v) = #{x : x.v = 4} = 2(k - 1), and F = 256 n_4(v) / 2 + 256 - 288.
   F is computed modulo 2^16 for all classes by a Walsh transform (2^12 sparse rows, each a dense transform of 2^20).
   A class c != 0 with q(c) = 0 and F(c) = 256 k - 288 mod 2^16, 1 <= k <= 32, is counted in a_k. Classes without
   a vector of norm 8 may land there too (they only add), so the program requires sum k a_k = 2,422,418,400, the half
   number of vectors of norm 8: then nothing was added. */
#include <immintrin.h>
static int16_t WA[NL] __attribute__((aligned(64)));
static __m512i WP[5]; static __mmask32 WNEG[5];
#define VADD _mm512_add_epi16
#define VSUB _mm512_sub_epi16
static inline __m512i bf_in(__m512i v, int s) {
  __m512i p = _mm512_permutexvar_epi16(WP[s], v);
  return _mm512_mask_mov_epi16(VADD(v, p), WNEG[s], VSUB(p, v));
}
static inline void r8(int16_t *b, int h) {
  for (int j = 0; j < h; j += 32) {
    __m512i v0 = _mm512_load_si512(b + j), v1 = _mm512_load_si512(b + j + h), v2 = _mm512_load_si512(b + j + 2 * h),
            v3 = _mm512_load_si512(b + j + 3 * h), v4 = _mm512_load_si512(b + j + 4 * h), v5 = _mm512_load_si512(b + j + 5 * h),
            v6 = _mm512_load_si512(b + j + 6 * h), v7 = _mm512_load_si512(b + j + 7 * h);
    __m512i a0 = VADD(v0, v1), a1 = VSUB(v0, v1), a2 = VADD(v2, v3), a3 = VSUB(v2, v3), a4 = VADD(v4, v5), a5 = VSUB(v4, v5),
            a6 = VADD(v6, v7), a7 = VSUB(v6, v7);
    __m512i b0 = VADD(a0, a2), b2 = VSUB(a0, a2), b1 = VADD(a1, a3), b3 = VSUB(a1, a3), b4 = VADD(a4, a6), b6 = VSUB(a4, a6),
            b5 = VADD(a5, a7), b7 = VSUB(a5, a7);
    _mm512_store_si512(b + j, VADD(b0, b4)); _mm512_store_si512(b + j + 4 * h, VSUB(b0, b4));
    _mm512_store_si512(b + j + h, VADD(b1, b5)); _mm512_store_si512(b + j + 5 * h, VSUB(b1, b5));
    _mm512_store_si512(b + j + 2 * h, VADD(b2, b6)); _mm512_store_si512(b + j + 6 * h, VSUB(b2, b6));
    _mm512_store_si512(b + j + 3 * h, VADD(b3, b7)); _mm512_store_si512(b + j + 7 * h, VSUB(b3, b7));
  }
}
static inline void r4(int16_t *b, int h) {
  for (int j = 0; j < h; j += 32) {
    __m512i v0 = _mm512_load_si512(b + j), v1 = _mm512_load_si512(b + j + h), v2 = _mm512_load_si512(b + j + 2 * h),
            v3 = _mm512_load_si512(b + j + 3 * h);
    __m512i a0 = VADD(v0, v1), a1 = VSUB(v0, v1), a2 = VADD(v2, v3), a3 = VSUB(v2, v3);
    _mm512_store_si512(b + j, VADD(a0, a2)); _mm512_store_si512(b + j + 2 * h, VSUB(a0, a2));
    _mm512_store_si512(b + j + h, VADD(a1, a3)); _mm512_store_si512(b + j + 3 * h, VSUB(a1, a3));
  }
}
static inline void r2(int16_t *b, int h) {
  for (int j = 0; j < h; j += 32) {
    __m512i x = _mm512_load_si512(b + j), y = _mm512_load_si512(b + j + h);
    _mm512_store_si512(b + j, VADD(x, y)); _mm512_store_si512(b + j + h, VSUB(x, y));
  }
}
static void stride_stages(int16_t *a, int n_log, int from, int to) {   /* strides 2^from .. 2^(to-1) on blocks of 2^to */
  int s = from;
  while (s < to) {
    int left = to - s, h = 1 << s;
    if (left >= 3) { for (int i = 0; i < (1 << n_log); i += 8 * h) r8(a + i, h); s += 3; }
    else if (left == 2) { for (int i = 0; i < (1 << n_log); i += 4 * h) r4(a + i, h); s += 2; }
    else { for (int i = 0; i < (1 << n_log); i += 2 * h) r2(a + i, h); s += 1; }
  }
}
static void wht(int16_t *a) {
  const int BL = 14;                /* blocks of 2^14 int16 = 32 KB stay in L1 for the strides below 2^14 */
  for (int base = 0; base < (int)NL; base += 1 << BL) {
    int16_t *b = a + base;
    for (int i = 0; i < (1 << BL); i += 32) {
      __m512i v = _mm512_load_si512(b + i);
      for (int s2 = 0; s2 < 5; s2++) v = bf_in(v, s2);
      _mm512_store_si512(b + i, v);
    }
    stride_stages(b, BL, 5, BL);
  }
  stride_stages(a, LB, BL, LB);
}
static uint32_t PHI[NV], PLO[NV];
static int count_walsh(long long *hist, long long *bad) {
  for (int s2 = 0; s2 < 5; s2++) {
    int16_t pi[32]; uint32_t m = 0;
    for (int l = 0; l < 32; l++) { pi[l] = (int16_t)(l ^ (1 << s2)); if (l >> s2 & 1) m |= 1u << l; }
    WP[s2] = _mm512_loadu_si512(pi); WNEG[s2] = m;
  }
  /* points: swap(T m), so that b(c, m) = c' . point in the new coordinates c' = T c; sorted by their top bits */
  static uint32_t pt[NV];
  for (int i = 0; i < NV; i++) {
    uint32_t t = tmap(MASK[i]);
    pt[i] = ((t & 0x55555555u) << 1) | ((t >> 1) & 0x55555555u);
  }
  qsort(pt, NV, sizeof(uint32_t), cmp);
  for (int i = 0; i < NV; i++) { PHI[i] = pt[i] >> LB; PLO[i] = pt[i] & (NL - 1); }
  memset(QLO, 0, sizeof QLO);
  for (uint32_t l = 0; l < NL; l++) if (qnew(l, 0, LB / 2)) QLO[l >> 6] |= 1ull << (l & 63);
  for (uint32_t t = 0; t < NB; t++) QHI[t] = (uint8_t)qnew(t << LB, LB / 2, 16);
  for (int v = 0; v < 33; v++) hist[v] = 0;
  *bad = 0;
  memset(WA, 0, sizeof WA);
  const __m512i c288 = _mm512_set1_epi16(288), lowb = _mm512_set1_epi16(255), lo256 = _mm512_set1_epi16(256),
                hi8192 = _mm512_set1_epi16(8192);
  __m512i kv[8];
  for (int k = 1; k < 8; k++) kv[k] = _mm512_set1_epi16((short)(256 * k));
  long long hk[8] = {0};
  for (uint32_t u = 0; u < NB; u++) {
    double ts = now();
    for (int i = 0; i < NV;) {      /* the points of one top value share the sign (-1)^(u . top) */
      uint32_t g = PHI[i];
      int16_t sg = __builtin_parity(u & g) ? -1 : 1;
      for (; i < NV && PHI[i] == g; i++) WA[PLO[i]] += sg;
    }
    wht(WA);
    double tp = now();
    uint64_t flip = QHI[u] ? ~0ull : 0;
    for (uint32_t w = 0; w < NL / 32; w++) {
      __m512i v = _mm512_load_si512((const void *)(WA + 32 * w));
      _mm512_store_si512((void *)(WA + 32 * w), _mm512_setzero_si512());
      uint32_t sel = (uint32_t)(~(QLO[w >> 1] ^ flip) >> (32 * (w & 1)));
      if (u == 0 && w == 0) sel &= ~1u;                       /* the class 0 */
      __m512i y = VADD(v, c288);                               /* 256 k for the classes with k pairs */
      __mmask32 ok = sel & _mm512_cmpeq_epi16_mask(_mm512_and_si512(y, lowb), _mm512_setzero_si512())
                     & _mm512_cmpge_epu16_mask(y, lo256) & _mm512_cmple_epu16_mask(y, hi8192);
      if (!ok) continue;
      __mmask32 seen = 0;
      for (int k = 1; k < 8; k++) {
        __mmask32 e = ok & _mm512_cmpeq_epi16_mask(y, kv[k]);
        hk[k] += __builtin_popcount(e); seen |= e;
      }
      __mmask32 rest = ok & ~seen;
      if (rest) {
        int16_t tmp[32] __attribute__((aligned(64)));
        _mm512_store_si512((void *)tmp, y);
        while (rest) { int b = __builtin_ctz(rest); rest &= rest - 1; hist[(uint16_t)tmp[b] >> 8]++; }
      }
    }
    T_PAIR += tp - ts; T_HIST += now() - tp;
  }
  for (int k = 1; k < 8; k++) hist[k] += hk[k];
  return 0;
}
#endif

int main(void) {
  for (int v = 0; v < 256; v++) KOF[v] = -1;
  KOF[0] = 0;
  for (int k = 2; k <= 32; k++) {
    int r = (k * (k - 1) / 2) % 256;
    if (KOF[r] != -1) { fprintf(stderr, "k(k-1)/2 mod 256 is not injective\n"); return 2; }
    KOF[r] = k;
  }
  char id[256];
  while (scanf("%255s", id) == 1) {
    int ok = 1;
    for (int i = 0; i < N && ok; i++)
      for (int j = 0; j <= i; j++) {
        long v;
        if (scanf("%ld", &v) != 1) { ok = 0; break; }
        G[i][j] = G[j][i] = v;
      }
    if (!ok) { printf("%s error input\n", id); fflush(stdout); return 1; }
    int even = 1;
    for (int i = 0; i < N; i++) if (G[i][i] & 1) even = 0;
    if (!even) { printf("%s error odd\n", id); fflush(stdout); continue; }
    double t0 = now();
    if (enumerate() < 0) { printf("%s error not-positive\n", id); fflush(stdout); continue; }
    if (small) { printf("%s error norm-below-4\n", id); fflush(stdout); continue; }
    if (overflow || nvec != NV) { printf("%s error n4=%d\n", id, overflow ? -1 : nvec); fflush(stdout); continue; }
    {
      static uint32_t s[NV];
      memcpy(s, MASK, sizeof s);
      qsort(s, NV, sizeof(uint32_t), cmp);
      int dup = 0;
      for (int i = 0; i < NV; i++) if (s[i] == 0 || (i && s[i] == s[i - 1])) dup = 1;
      if (dup) { printf("%s error masks-not-distinct\n", id); fflush(stdout); continue; }
    }
    T_ENUM += now() - t0;
    if (symplectic() < 0) { printf("%s error det-even\n", id); fflush(stdout); continue; }
    long long hist[33], bad;
#ifdef WALSH
    count_walsh(hist, &bad);
    long long s = 0;
    int kmax = 1;
    for (int k = 1; k <= 32; k++) { s += k * hist[k]; if (hist[k]) kmax = k; }
    if (s != NORM8_PAIRS) { printf("%s error sum-k-a_k=%lld\n", id, s); fflush(stdout); continue; }
#else
    count(hist, &bad);
    if (bad) { printf("%s error bad-counts=%lld\n", id, bad); fflush(stdout); continue; }
    long long s = 0;
    int kmax = 1;
    for (int k = 2; k <= 32; k++) { s += k * hist[k]; if (hist[k]) kmax = k; }
    hist[1] = NORM8_PAIRS - s;
#endif
    printf("%s %d", id, nvec);
    for (int k = 1; k <= kmax; k++) printf(" %lld", hist[k]);
    printf("\n");
    fflush(stdout);
  }
  if (getenv("FP_TIME")) fprintf(stderr, "enum %.3f pairs %.3f hist %.3f\n", T_ENUM, T_PAIR, T_HIST);
  return 0;
}
