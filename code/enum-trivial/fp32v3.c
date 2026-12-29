/* fp32v3: minimal vectors (Fincke-Pohst) + frame histogram a_k on L/2L for an extremal even unimodular lattice of rank 32.
   Drop-in replacement for fp32v2.c (2026-12-25): same stdin, same env (TOPMIN, MINOUT, FPV), same exit codes, and the
   same output bit for bit (hist0, histmin, top, lines, pairs_even, and the MINOUT file byte for byte); only the
   timings and "nodes" (enumeration tree size) change. Changes against fp32v2.c:
   - the table scan counts the values 1,3,6,10,15,21 in byte lanes (masked adds, summed every 255 blocks); only the
     other nonzero values (larger triangular numbers, the 108 of minimal classes, anything invalid) go one by one.
     fp32v2 handled every value > 3 one by one, about 7.5e7 classes per lattice (scan 0.85 s -> 0.3 s);
   - before the enumeration the basis is chosen as in enum-trivial/nb.reduce_for_enum (ENUMRED=10 tries of a random
     permutation + LLL, the smallest Gaussian estimate of the tree is kept; ENUMRED=0 turns it off). The vectors are
     mapped back to the input basis, signed and sorted into the exact order of fp32v2 on the input Gram;
   - partner buckets of <= 8 vectors are paired 16/w vectors at a time (w = 4 or 8 lanes each) instead of one
     16-lane vector per vector, so PL=13 (512 KiB table, for 1 MiB L2 such as Zen 4) costs about what PL=12 does.
   fp32v2.c notes, still valid:
   - counts in a uint8 table of 2^(32-PL) entries (1 MiB for PL=12) instead of uint16 (2 MiB);
   - pairs are generated in chunks of CHUNK and counted at once (the pair buffer stays in L1/L2);
   - every minimal class receives exactly 620 even pairs (the shell of norm 4 is a 7-design: 1240 vectors w with
     |v.w|=2 for each v), so minimal classes are recognised by the value 620 mod 256 = 108 and checked to number 73,440.
     Any count that is not a triangular number <= 253 or 108 aborts (exit 2), so uint8 overflow cannot pass silently;
   - Fincke-Pohst keeps the centres as partial sums (fplll style).
   Build: gcc -O3 -march=native -o fp32v3 fp32v3.c -lm   (-DPL=13 for 1 MiB L2; AVX-512F/BW, else AVX2, else scalar) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#if defined(__AVX512F__) && defined(__AVX512BW__)
#include <immintrin.h>
#define V512 1
#elif defined(__AVX2__)
#include <immintrin.h>
static int32_t CPERM[256][8];  /* lane permutation that packs the lanes selected by an 8-bit mask */
#endif
#define N 32
#ifndef PL
#define PL 12
#endif
#define S (32-PL)
#define TS (1u<<S)
#ifndef CHUNK
#define CHUNK 32768
#endif
#ifndef PFD
#define PFD 32
#endif
#define MAXM 256
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long G[N][N];
static int8_t *X; static int nX=0, capX=0;
static void addvec(const int *x){ if(nX==capX){capX=capX?2*capX:131072; X=realloc(X,(size_t)capX*N);} for(int i=0;i<N;i++) X[(size_t)nX*N+i]=(int8_t)x[i]; nX++; }
/* Fincke-Pohst over half of the vectors with 0 < Q <= bound; centres as partial sums */
static long enumerate(double bound){
  static double q[N][N], ps[N][N+1]; double A[N][N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)A[i][j]=G[i][j];
  for(int i=0;i<N;i++){ for(int j=i;j<N;j++){ double s=A[i][j]; for(int k=0;k<i;k++) s-=q[k][i]*q[k][j]*q[k][k]; if(j==i) q[i][i]=s; else q[i][j]=s/q[i][i]; } }
  int beg[N], x[N], top_zero[N]; double c[N], l[N], ub[N]; long nodes=0;
  for(int k=0;k<N;k++){ x[k]=0; beg[k]=N-1; for(int j=0;j<=N;j++) ps[k][j]=0; }
  double r=bound+1e-6;
  int i=N-1; c[i]=0; l[i]=0; top_zero[i]=1;
  { double t=sqrt((r-l[i])/q[i][i]); ub[i]=floor(c[i]+t); x[i]=(int)ceil(c[i]-t); if(x[i]<0) x[i]=0; }
  for(;;){
    nodes++;
    if(x[i]>ub[i]){ i++; if(i>=N) break; x[i]++; continue; }
    double d=x[i]-c[i]; double li=l[i]+q[i][i]*d*d;
    if(i==0){
      if(li>1e-6){ int nz=0; for(int k=0;k<N;k++) if(x[k]){nz=1;break;} if(nz) addvec(x); }
      x[i]++; continue;
    }
    int tz=top_zero[i] && x[i]==0; int k=i-1;
    for(int j=beg[i];j>=i;j--) ps[k][j]=ps[k][j+1]-q[k][j]*x[j];
    if(beg[i]>beg[k]) beg[k]=beg[i];
    beg[i]=i;
    i=k; l[i]=li; c[i]=ps[k][k+1]; top_zero[i]=tz;
    double rem=r-l[i]; if(rem<0) rem=0; double t=sqrt(rem/q[i][i]); ub[i]=floor(c[i]+t); x[i]=(int)ceil(c[i]-t);
    if(tz && x[i]<0) x[i]=0;
    if(tz && i==0 && x[i]==0) x[i]=1;
  }
  return nodes;
}
/* basis selection for the enumeration (as enum-trivial/nb.reduce_for_enum): ENUMRED tries of a random permutation
   followed by LLL (delta 0.99); the basis with the smallest Gaussian estimate of the tree size is kept.
   The minimal vectors are mapped back to the input basis, signed (last nonzero coordinate > 0) and sorted
   lexicographically from the last coordinate: exactly the order in which enumerate() lists them on the input Gram,
   so MINOUT, hist0 and top are those of the input basis. Only "nodes" changes. */
static double enum_est(long H[N][N]){
  double q[N][N], B[N];
  for(int i=0;i<N;i++){ for(int j=0;j<=i;j++){ double s=H[i][j]; for(int k=0;k<j;k++) s-=q[i][k]*q[j][k]*B[k]; if(j==i) B[i]=s; else q[i][j]=s/B[j]; } if(B[i]<=0) return 1e300; }
  double e=0, pr=1;
  for(int k=1;k<=N;k++){ pr*=sqrt(B[N-k]); e+=pow(M_PI,k/2.0)/tgamma(k/2.0+1)*pow(2.0,k)/pr; }
  return e;
}
static void lll_gram(long H[N][N], long U[N][N]){
  double mu[N][N], B[N]; const double delta=0.99;
  B[0]=H[0][0]; int k=1, guard=0;
  while(k<N && guard++<200000){
    for(int j=0;j<k;j++){ double s=H[k][j]; for(int l=0;l<j;l++) s-=mu[j][l]*mu[k][l]*B[l]; mu[k][j]=s/B[j]; }
    for(int j=k-1;j>=0;j--){ double m=mu[k][j]; if(fabs(m)>0.5){ long qq=lround(m);
        for(int i=0;i<N;i++) H[k][i]-=qq*H[j][i];
        for(int i=0;i<N;i++) H[i][k]-=qq*H[i][j];
        for(int i=0;i<N;i++) U[i][k]-=qq*U[i][j];
        for(int l=0;l<j;l++){ mu[k][l]-=qq*mu[j][l]; } mu[k][j]-=qq; } }
    double s=H[k][k]; for(int l=0;l<k;l++) s-=mu[k][l]*mu[k][l]*B[l]; B[k]=s;
    if(B[k] < (delta-mu[k][k-1]*mu[k][k-1])*B[k-1]){
      for(int i=0;i<N;i++){ long t=H[k][i]; H[k][i]=H[k-1][i]; H[k-1][i]=t; }
      for(int i=0;i<N;i++){ long t=H[i][k]; H[i][k]=H[i][k-1]; H[i][k-1]=t; }
      for(int i=0;i<N;i++){ long t=U[i][k]; U[i][k]=U[i][k-1]; U[i][k-1]=t; }
      if(k>1) k--; else B[0]=H[0][0];
    } else k++;
  }
}
static long G0[N][N], UB[N][N];
static int cmpvec(const void*a,const void*b){ const int8_t*x=a,*y=b; for(int i=N-1;i>=0;i--) if(x[i]!=y[i]) return x[i]<y[i]?-1:1; return 0; }
static int select_basis(int tries){
  static long H[N][N], Hb[N][N], Ut[N][N], Ub[N][N];
  memcpy(Hb,G,sizeof Hb); for(int i=0;i<N;i++)for(int j=0;j<N;j++) Ub[i][j]=(i==j);
  double be=enum_est(Hb); int acc=0; uint64_t rs=0x9E3779B97F4A7C15ull;
  for(int t=0;t<tries;t++){ int P[N]; for(int i=0;i<N;i++) P[i]=i;
    for(int i=N-1;i>0;i--){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; int j=(int)(rs%(uint64_t)(i+1)); int x=P[i];P[i]=P[j];P[j]=x; }
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){ H[i][j]=Hb[P[i]][P[j]]; Ut[i][j]=Ub[i][P[j]]; }
    lll_gram(H,Ut); double e=enum_est(H);
    if(e<be){ be=e; memcpy(Hb,H,sizeof H); memcpy(Ub,Ut,sizeof Ut); acc++; } }
  memcpy(G0,G,sizeof G0); memcpy(UB,Ub,sizeof Ub);
  if(acc) memcpy(G,Hb,sizeof Hb);
  return acc;
}
/* map the enumerated vectors (coordinates in the selected basis) back to the input basis, sign and sort them */
static int unselect(void){
  int y[N];
  for(int v=0;v<nX;v++){ int8_t*x=X+(size_t)v*N; for(int i=0;i<N;i++) y[i]=x[i];
    int z[N]; for(int i=0;i<N;i++){ long a=0; for(int j=0;j<N;j++) a+=UB[i][j]*y[j]; if(a<-127||a>127) return 1; z[i]=(int)a; }
    int sg=1; for(int i=N-1;i>=0;i--) if(z[i]){ sg=z[i]>0?1:-1; break; }
    for(int i=0;i<N;i++) x[i]=(int8_t)(sg*z[i]); }
  qsort(X,nX,N,cmpvec);
  memcpy(G,G0,sizeof G0);
  return 0;
}
static const int TRI[]={1,3,6,10,15,21,28,36,45,55,66,78,91,105,120,136,153,171,190,210,231,253};
#define NTRI 22
#define MINV 108   /* 620 mod 256 */
int main(int argc,char**argv){
  (void)argc;(void)argv;
  int topmin=getenv("TOPMIN")?atoi(getenv("TOPMIN")):66;
#if !defined(V512) && defined(__AVX2__)
  for(int m=0;m<256;m++){ int k=0; for(int l=0;l<8;l++) if(m>>l&1) CPERM[m][k++]=l; while(k<8) CPERM[m][k++]=0; }
#endif
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(scanf("%ld",&G[i][j])!=1) return 1;
  double t0=now();
  int tries=getenv("ENUMRED")?atoi(getenv("ENUMRED")):10, sel=tries>0?select_basis(tries):0;
  long nodes=enumerate(4.0);
  if(sel && unselect()){ fprintf(stderr,"minimal vector outside int8 in the input basis\n"); return 1; }
  double t1=now();
  long cnt[5]={0};
  for(int v=0;v<nX;v++){ long s=0; int8_t*x=X+(size_t)v*N; for(int i=0;i<N;i++){ long a=0; for(int j=0;j<N;j++) a+=G[i][j]*x[j]; s+=a*x[i]; } if(s<0||s>4){fprintf(stderr,"bad norm\n");return 1;} cnt[s]++; }
  if(cnt[2]||cnt[1]||cnt[3]||cnt[4]!=73440){ printf("{\"extremal\":false,\"n2\":%ld,\"n4\":%ld}\n",cnt[2],cnt[4]); return 0; }
  { char*fn=getenv("MINOUT"); if(fn){FILE*fo=fopen(fn,"wb"); fwrite(X,1,(size_t)nX*N,fo); fclose(fo);} }
  int n=nX; uint32_t *b=malloc(4L*n), *beta=malloc(4L*n);
  uint32_t Gm[N]; for(int i=0;i<N;i++){Gm[i]=0; for(int j=0;j<N;j++) if(G[i][j]&1) Gm[i]|=1u<<j;}
  for(int v=0;v<n;v++){ uint32_t bb=0; for(int i=0;i<N;i++) if(X[(size_t)v*N+i]&1) bb|=1u<<i; b[v]=bb; uint32_t be=0; for(int i=0;i<N;i++) if(__builtin_popcount(Gm[i]&bb)&1) be|=1u<<i; beta[v]=be; }
  int Gn=1<<PL; int *st=calloc(Gn+1,sizeof(int));
  for(int v=0;v<n;v++) st[(b[v]>>S)+1]++;
  for(int g=0;g<Gn;g++) st[g+1]+=st[g];
  uint32_t *sb=malloc(4L*n+64), *sbe=malloc(4L*n+64); int *fill=malloc(sizeof(int)*Gn); memcpy(fill,st,sizeof(int)*Gn);
  for(int v=0;v<n;v++){int g=b[v]>>S; sb[fill[g]]=b[v]; sbe[fill[g]]=beta[v]; fill[g]++;}
  uint8_t *T8=aligned_alloc(64,TS); memset(T8,0,TS);
  uint32_t *buf=malloc(4L*(CHUNK+(1<<16))+256);
  long tv[256]={0}; long pairs_even=0, nz=0; double tgen=0, tsc=0;
  int ntop=0, captop=4096; uint32_t *TOP=malloc(4L*captop); int *TOPK=malloc(sizeof(int)*captop);
  for(int p=0;p<Gn;p++){
    double ta=now(); long nb=0;
#define FLUSH { pairs_even+=nb; long k=0; for(;k+4<=nb;k+=4){ PF; T8[buf[k]]++; T8[buf[k+1]]++; T8[buf[k+2]]++; T8[buf[k+3]]++; } for(;k<nb;k++) T8[buf[k]]++; nb=0; }
#if PFD>0
#define PF __builtin_prefetch(T8+buf[k+PFD])
#else
#define PF
#endif
    for(int g=0;g<Gn;g++){ int h=g^p; if(h<g) continue;
      if(nb>CHUNK) FLUSH;
      int a0=st[g],a1=st[g+1],c0=st[h],c1=st[h+1];
#ifdef V512
      /* small partner bucket (<= 8 vectors, common for PL >= 13): 16/w vectors of bucket g share one 16-lane vector,
         each against the partner bucket repeated in groups of w = 4 or 8 lanes */
      if(h!=g && c1-c0<=8){ int sh=c1-c0; if(!sh||a0==a1) continue;
        int w=sh<=4?4:8, r=16/w;
        const __m512i idx=w==4?_mm512_set_epi32(3,3,3,3,2,2,2,2,1,1,1,1,0,0,0,0):_mm512_set_epi32(1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0);
        __mmask16 lh=w==4?(__mmask16)(((1u<<sh)-1)*0x1111u):(__mmask16)(((1u<<sh)-1)*0x0101u);
        __m512i bw=w==4?_mm512_broadcast_i32x4(_mm_maskz_loadu_epi32((__mmask8)((1u<<sh)-1),sb+c0))
                       :_mm512_broadcast_i32x8(_mm256_maskz_loadu_epi32((__mmask8)((1u<<sh)-1),sb+c0));
        const __m512i vm=_mm512_set1_epi32(TS-1), one=_mm512_set1_epi32(1);
        for(int i=a0;i<a1;i+=r){ int ri=a1-i; if(ri>r) ri=r;
          __mmask16 lm=lh&(__mmask16)(w==4?(ri>=4?0xFFFFu:(1u<<(4*ri))-1):(ri>=2?0xFFFFu:0x00FFu));
          __mmask16 li=(__mmask16)((1u<<ri)-1);
          __m512i vb=_mm512_permutexvar_epi32(idx,_mm512_maskz_loadu_epi32(li,sb+i)), ve=_mm512_permutexvar_epi32(idx,_mm512_maskz_loadu_epi32(li,sbe+i));
#ifdef __AVX512VPOPCNTDQ__
          __m512i par=_mm512_and_si512(_mm512_popcnt_epi32(_mm512_and_si512(ve,bw)),one);
#else
          __m512i par=_mm512_and_si512(ve,bw);
          par=_mm512_xor_si512(par,_mm512_srli_epi32(par,16)); par=_mm512_xor_si512(par,_mm512_srli_epi32(par,8));
          par=_mm512_xor_si512(par,_mm512_srli_epi32(par,4));  par=_mm512_xor_si512(par,_mm512_srli_epi32(par,2));
          par=_mm512_and_si512(_mm512_xor_si512(par,_mm512_srli_epi32(par,1)),one);
#endif
          __mmask16 ev=_mm512_mask_cmpeq_epi32_mask(lm,par,_mm512_setzero_si512());
          _mm512_storeu_si512((void*)(buf+nb),_mm512_maskz_compress_epi32(ev,_mm512_and_si512(_mm512_xor_si512(vb,bw),vm)));
          nb+=__builtin_popcount(ev); }
        continue; }
#endif
      for(int i=a0;i<a1;i++){ uint32_t bi=sb[i], ei=sbe[i]; int j0=(h==g)?i+1:c0;
        if(nb>CHUNK) FLUSH;
#ifdef V512
        __m512i vb=_mm512_set1_epi32(bi), ve=_mm512_set1_epi32(ei), vm=_mm512_set1_epi32(TS-1), one=_mm512_set1_epi32(1);
        for(int j=j0;j<c1;j+=16){ int rem=c1-j; __mmask16 lm=rem>=16?0xFFFF:(__mmask16)((1u<<rem)-1);
          __m512i sj=_mm512_maskz_loadu_epi32(lm,sb+j);
#ifdef __AVX512VPOPCNTDQ__
          __m512i par=_mm512_and_si512(_mm512_popcnt_epi32(_mm512_and_si512(ve,sj)),one);
#else
          __m512i par=_mm512_and_si512(ve,sj);
          par=_mm512_xor_si512(par,_mm512_srli_epi32(par,16)); par=_mm512_xor_si512(par,_mm512_srli_epi32(par,8));
          par=_mm512_xor_si512(par,_mm512_srli_epi32(par,4));  par=_mm512_xor_si512(par,_mm512_srli_epi32(par,2));
          par=_mm512_and_si512(_mm512_xor_si512(par,_mm512_srli_epi32(par,1)),one);
#endif
          __mmask16 ev=_mm512_mask_cmpeq_epi32_mask(lm,par,_mm512_setzero_si512());
          __m512i c=_mm512_and_si512(_mm512_xor_si512(vb,sj),vm);
          /* compress in a register, then a plain store: compress-to-memory is slow on Intel and very slow on AMD Zen 4 */
          _mm512_storeu_si512((void*)(buf+nb),_mm512_maskz_compress_epi32(ev,c));
          nb+=__builtin_popcount(ev); }
#elif defined(__AVX2__)
        __m256i vb=_mm256_set1_epi32(bi), ve=_mm256_set1_epi32(ei), vm=_mm256_set1_epi32(TS-1), one=_mm256_set1_epi32(1);
        int j=j0;
        for(;j+8<=c1;j+=8){ __m256i sj=_mm256_loadu_si256((const __m256i*)(sb+j));
          __m256i par=_mm256_and_si256(ve,sj);
          par=_mm256_xor_si256(par,_mm256_srli_epi32(par,16)); par=_mm256_xor_si256(par,_mm256_srli_epi32(par,8));
          par=_mm256_xor_si256(par,_mm256_srli_epi32(par,4));  par=_mm256_xor_si256(par,_mm256_srli_epi32(par,2));
          par=_mm256_and_si256(_mm256_xor_si256(par,_mm256_srli_epi32(par,1)),one);
          int ev=_mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(par,_mm256_setzero_si256())));
          __m256i c=_mm256_and_si256(_mm256_xor_si256(vb,sj),vm);
          _mm256_storeu_si256((__m256i*)(buf+nb),_mm256_permutevar8x32_epi32(c,_mm256_loadu_si256((const __m256i*)CPERM[ev])));
          nb+=__builtin_popcount(ev); }
        for(;j<c1;j++){ uint32_t sj=sb[j]; buf[nb]=(bi^sj)&(TS-1); nb+=1-(__builtin_popcount(ei&sj)&1); }
#else
        for(int j=j0;j<c1;j++){ uint32_t sj=sb[j]; buf[nb]=(bi^sj)&(TS-1); nb+=1-(__builtin_popcount(ei&sj)&1); }
#endif
      } }
    FLUSH;
    double tb=now(); tgen+=tb-ta;
    /* scan: count classes with value 1 and 3 by vector compares, larger values one by one; record top classes; clear */
#ifdef V512
    /* the six commonest values (1,3,6,10,15,21) are counted in byte lanes and summed every 255 blocks;
       every other nonzero value (larger triangular numbers, 108, or anything invalid) is handled one by one */
    { const __m512i one8=_mm512_set1_epi8(1), z=_mm512_setzero_si512();
      const __m512i c1=_mm512_set1_epi8(1),c3=_mm512_set1_epi8(3),c6=_mm512_set1_epi8(6),c10=_mm512_set1_epi8(10),c15=_mm512_set1_epi8(15),c21=_mm512_set1_epi8(21);
      __m512i A1=z,A3=z,A6=z,A10=z,A15=z,A21=z; int nb8=0;
#define HS(A) _mm512_reduce_add_epi64(_mm512_sad_epu8(A,z))
#define FL8 { long s1=HS(A1),s3=HS(A3),s6=HS(A6),s10=HS(A10),s15=HS(A15),s21=HS(A21); tv[1]+=s1; tv[3]+=s3; tv[6]+=s6; tv[10]+=s10; tv[15]+=s15; tv[21]+=s21; nz+=s1+s3+s6+s10+s15+s21; A1=A3=A6=A10=A15=A21=z; nb8=0; }
      for(long o=0;o<TS;o+=64){ __m512i v=_mm512_load_si512((void*)(T8+o));
        __mmask64 m1=_mm512_cmpeq_epi8_mask(v,c1), m3=_mm512_cmpeq_epi8_mask(v,c3), m6=_mm512_cmpeq_epi8_mask(v,c6),
                  m10=_mm512_cmpeq_epi8_mask(v,c10), m15=_mm512_cmpeq_epi8_mask(v,c15), m21=_mm512_cmpeq_epi8_mask(v,c21);
        A1=_mm512_mask_add_epi8(A1,m1,A1,one8); A3=_mm512_mask_add_epi8(A3,m3,A3,one8); A6=_mm512_mask_add_epi8(A6,m6,A6,one8);
        A10=_mm512_mask_add_epi8(A10,m10,A10,one8); A15=_mm512_mask_add_epi8(A15,m15,A15,one8); A21=_mm512_mask_add_epi8(A21,m21,A21,one8);
        __mmask64 rest=_mm512_test_epi8_mask(v,v)&~(m1|m3|m6|m10|m15|m21);
        while(rest){ int t=__builtin_ctzll(rest); rest&=rest-1; { int m=T8[o+t]; tv[m]++; nz++; if(m>=topmin && m!=MINV){ if(ntop==captop){captop*=2; TOP=realloc(TOP,4L*captop); TOPK=realloc(TOPK,sizeof(int)*captop);} TOP[ntop]=((uint32_t)p<<S)|(uint32_t)(o+t); TOPK[ntop]=m; ntop++; } } }
        _mm512_store_si512((void*)(T8+o),z);
        if(++nb8==255) FL8 }
      FL8 }
#elif defined(__AVX2__)
    { const __m256i z=_mm256_setzero_si256();
      const __m256i c1=_mm256_set1_epi8(1),c3=_mm256_set1_epi8(3),c6=_mm256_set1_epi8(6),c10=_mm256_set1_epi8(10),c15=_mm256_set1_epi8(15),c21=_mm256_set1_epi8(21);
      __m256i A1=z,A3=z,A6=z,A10=z,A15=z,A21=z; int nb8=0;
#define HS2(A) ({ __m256i q=_mm256_sad_epu8(A,z); (long)_mm256_extract_epi64(q,0)+_mm256_extract_epi64(q,1)+_mm256_extract_epi64(q,2)+_mm256_extract_epi64(q,3); })
#define FL8 { long s1=HS2(A1),s3=HS2(A3),s6=HS2(A6),s10=HS2(A10),s15=HS2(A15),s21=HS2(A21); tv[1]+=s1; tv[3]+=s3; tv[6]+=s6; tv[10]+=s10; tv[15]+=s15; tv[21]+=s21; nz+=s1+s3+s6+s10+s15+s21; A1=A3=A6=A10=A15=A21=z; nb8=0; }
      for(long o=0;o<TS;o+=32){ __m256i v=_mm256_load_si256((const __m256i*)(T8+o));
        __m256i e1=_mm256_cmpeq_epi8(v,c1),e3=_mm256_cmpeq_epi8(v,c3),e6=_mm256_cmpeq_epi8(v,c6),e10=_mm256_cmpeq_epi8(v,c10),e15=_mm256_cmpeq_epi8(v,c15),e21=_mm256_cmpeq_epi8(v,c21);
        A1=_mm256_sub_epi8(A1,e1); A3=_mm256_sub_epi8(A3,e3); A6=_mm256_sub_epi8(A6,e6); A10=_mm256_sub_epi8(A10,e10); A15=_mm256_sub_epi8(A15,e15); A21=_mm256_sub_epi8(A21,e21);
        __m256i kn=_mm256_or_si256(_mm256_or_si256(_mm256_or_si256(e1,e3),_mm256_or_si256(e6,e10)),_mm256_or_si256(_mm256_or_si256(e15,e21),_mm256_cmpeq_epi8(v,z)));
        uint32_t rest=~(uint32_t)_mm256_movemask_epi8(kn);
        while(rest){ int t=__builtin_ctz(rest); rest&=rest-1; { int m=T8[o+t]; tv[m]++; nz++; if(m>=topmin && m!=MINV){ if(ntop==captop){captop*=2; TOP=realloc(TOP,4L*captop); TOPK=realloc(TOPK,sizeof(int)*captop);} TOP[ntop]=((uint32_t)p<<S)|(uint32_t)(o+t); TOPK[ntop]=m; ntop++; } } }
        _mm256_store_si256((__m256i*)(T8+o),z);
        if(++nb8==255) FL8 }
      FL8 }
#else
    { uint64_t *W=(uint64_t*)T8; for(long w=0;w<TS/8;w++){ uint64_t x=W[w]; if(!x) continue; W[w]=0;
        for(int t=0;t<8;t++){ int m=(x>>(8*t))&255; if(!m) continue; nz++; tv[m]++;
          if(m>=topmin && m!=MINV){ if(ntop==captop){captop*=2; TOP=realloc(TOP,4L*captop); TOPK=realloc(TOPK,sizeof(int)*captop);} TOP[ntop]=((uint32_t)p<<S)|(uint32_t)(8*w+t); TOPK[ntop]=m; ntop++; } } } }
#endif
    tsc+=now()-tb;
  }
  long hist0[MAXM]={0}; long s=0;
  for(int q=0;q<NTRI;q++){ hist0[TRI[q]]=tv[TRI[q]]; s+=tv[TRI[q]]; }
  if(tv[MINV]!=n || nz!=s+tv[MINV]){ fprintf(stderr,"check failed: value-108 classes %ld (want %d), nonzero %ld, triangular %ld\n",tv[MINV],n,nz,s); return 2; }
  double t2=now();
  printf("{\"extremal\":true,\"lines\":%d,\"nodes\":%ld,\"t_enum\":%.3f,\"t_xor\":%.3f,\"pairs_even\":%ld,\"sat\":0,\"hist0\":[",n,nodes,t1-t0,t2-t1,pairs_even);
  int f=1; for(int m=1;m<MAXM;m++) if(hist0[m]){printf("%s[%d,%ld]",f?"":",",m,hist0[m]);f=0;}
  printf("],\"histmin\":[[620,%d]],\"top\":[",n);
  for(int t=0;t<ntop;t++) printf("%s[%u,%d]",t?",":"",TOP[t],TOPK[t]);
  printf("]}\n");
  if(getenv("FPV")) fprintf(stderr,"gen+count %.2f scan %.2f\n",tgen,tsc);
  return 0;
}
