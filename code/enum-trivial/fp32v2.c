/* fp32v2: minimal vectors (Fincke-Pohst) + frame histogram a_k on L/2L for an extremal even unimodular lattice of rank 32.
   Same output as fp32.c (hist0 identical) plus "top": classes hit by >= TOPMIN orthogonal pairs (TOPMIN=66, i.e. k>=12 frames).
   stdin: 32x32 Gram. argv[1]: ignored (kept for compatibility; one thread). env MINOUT=file writes the minimal vectors (int8 x 32).
   Changes against fp32.c (2026-12-24):
   - counts in a uint8 table of 2^(32-PL) entries (1 MiB for PL=12, fits L2) instead of uint16 (2 MiB);
   - pairs are generated in chunks of CHUNK and counted at once (the pair buffer stays in L1/L2);
   - the histogram comes from a 64-byte vector scan of the table, not from a list of touched classes;
   - every minimal class receives exactly 620 even pairs (the shell of norm 4 is a 7-design: 1240 vectors w with
     |v.w|=2 for each v), so minimal classes are recognised by the value 620 mod 256 = 108 and checked to number 73,440.
     Any count that is not a triangular number <= 253 or 108 aborts (exit 2), so uint8 overflow cannot pass silently;
   - Fincke-Pohst keeps the centres as partial sums (fplll style).
   Build: gcc -O3 -march=native -o fp32v2 fp32v2.c -lm   (AVX-512F/BW used when available, scalar otherwise) */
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
  long nodes=enumerate(4.0);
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
    for(long o=0;o<TS;o+=64){ __m512i v=_mm512_load_si512((void*)(T8+o));
      __mmask64 nzm=_mm512_test_epi8_mask(v,v); if(!nzm) continue; nz+=__builtin_popcountll(nzm);
      tv[1]+=__builtin_popcountll(_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(1)));
      tv[3]+=__builtin_popcountll(_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(3)));
      __mmask64 big=_mm512_cmpgt_epu8_mask(v,_mm512_set1_epi8(3));
      while(big){ int t=__builtin_ctzll(big); big&=big-1; int m=T8[o+t]; tv[m]++;
        if(m>=topmin && m!=MINV){ if(ntop==captop){captop*=2; TOP=realloc(TOP,4L*captop); TOPK=realloc(TOPK,sizeof(int)*captop);} TOP[ntop]=((uint32_t)p<<S)|(uint32_t)(o+t); TOPK[ntop]=m; ntop++; } }
      _mm512_store_si512((void*)(T8+o),_mm512_setzero_si512()); }
#elif defined(__AVX2__)
    for(long o=0;o<TS;o+=32){ __m256i v=_mm256_load_si256((const __m256i*)(T8+o)); __m256i z=_mm256_setzero_si256();
      uint32_t zm=(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(v,z)); if(zm==0xFFFFFFFFu) continue; nz+=32-__builtin_popcount(zm);
      tv[1]+=__builtin_popcount((uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(v,_mm256_set1_epi8(1))));
      tv[3]+=__builtin_popcount((uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(v,_mm256_set1_epi8(3))));
      uint32_t big=(uint32_t)_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_max_epu8(v,_mm256_set1_epi8(4)),v));
      while(big){ int t=__builtin_ctz(big); big&=big-1; int m=T8[o+t]; tv[m]++;
        if(m>=topmin && m!=MINV){ if(ntop==captop){captop*=2; TOP=realloc(TOP,4L*captop); TOPK=realloc(TOPK,sizeof(int)*captop);} TOP[ntop]=((uint32_t)p<<S)|(uint32_t)(o+t); TOPK[ntop]=m; ntop++; } }
      _mm256_store_si256((__m256i*)(T8+o),z); }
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
