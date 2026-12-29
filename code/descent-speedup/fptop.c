/* fp32: minimal vectors (Fincke-Pohst) + XOR-pair histograms on L/2L for an extremal even unimodular lattice of rank 32.
   stdin: 32x32 Gram (integers). stdout: JSON with hist0 (m -> #non-minimal q=0 classes hit by m orthogonal pairs),
   histmin (m -> #minimal classes hit by m even pairs), timings. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <immintrin.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#define N 32
/* parity of each 32-bit lane (only bit 0 is used): popcount where AVX512-VPOPCNTDQ exists, else shifts and XOR */
#ifdef __AVX512VPOPCNTDQ__
#define PAR32(x) _mm512_popcnt_epi32(x)
#else
static inline __m512i PAR32(__m512i x){ x=_mm512_xor_si512(x,_mm512_srli_epi32(x,16)); x=_mm512_xor_si512(x,_mm512_srli_epi32(x,8));
  x=_mm512_xor_si512(x,_mm512_srli_epi32(x,4)); x=_mm512_xor_si512(x,_mm512_srli_epi32(x,2)); return _mm512_xor_si512(x,_mm512_srli_epi32(x,1)); }
#endif
#ifndef NTOPMAX
#define NTOPMAX 65536
#endif
#ifndef TOPM
#define TOPM 78
#endif
#ifndef PL
#define PL 12
#endif
#define S (32-PL)
#define TS (1u<<S)
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long G[N][N]; static uint32_t TOP[NTOPMAX]; static int TOPK[NTOPMAX]; static int ntop=0; static double tinc=0,tscan=0;
static int8_t *X; static int nX=0, capX=0;
static void addvec(const int *x){ if(nX==capX){capX=capX?2*capX:131072; X=realloc(X,(size_t)capX*N);} for(int i=0;i<N;i++) X[(size_t)nX*N+i]=(int8_t)x[i]; nX++; }
/* Fincke-Pohst, half of the vectors with 0 < Q <= bound */
static long enumerate(double bound){
  double q[N][N]; double A[N][N];
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)A[i][j]=G[i][j];
  /* q: A = R^T D R style: q[i][i]=d_i, q[i][j]=mu (j>i) */
  for(int i=0;i<N;i++){ for(int j=i;j<N;j++){ double s=A[i][j]; for(int k=0;k<i;k++) s-=q[k][i]*q[k][j]*q[k][k]; if(j==i) q[i][i]=s; else q[i][j]=s/q[i][i]; } }
  int x[N]; double c[N], l[N]; long nodes=0;
  int i=N-1; double ub[N];
  for(int k=0;k<N;k++)x[k]=0;
  l[N-1]=0; c[N-1]=0;
  /* start */
  double r=bound+1e-6;
  /* recursive via explicit stack */
  int dir[N]; int top_zero[N];
  i=N-1; c[i]=0; l[i]=0; top_zero[i]=1;
  { double t=sqrt((r-l[i])/q[i][i]); ub[i]=floor(c[i]+t); x[i]=(int)ceil(c[i]-t); if(top_zero[i] && x[i]<0) x[i]=0; }
  for(;;){
    nodes++;
    if(x[i]>ub[i]){ i++; if(i>=N) break; x[i]++; continue; }
    double d=x[i]-c[i]; double li=l[i]+q[i][i]*d*d;
    if(i==0){
      if(li>1e-6){ /* skip zero vector */
        int nz=0; for(int k=0;k<N;k++) if(x[k]) {nz=1;break;}
        if(nz) addvec(x);
      }
      x[i]++; continue;
    }
    /* descend */
    int tz = top_zero[i] && x[i]==0;
    i--; l[i]=li; double s=0; for(int j=i+1;j<N;j++) s+=q[i][j]*x[j]; c[i]=-s; top_zero[i]=tz;
    double rem=r-l[i]; if(rem<0) rem=0; double t=sqrt(rem/q[i][i]); ub[i]=floor(c[i]+t); x[i]=(int)ceil(c[i]-t);
    if(tz && x[i]<0) x[i]=0;  /* first nonzero from the top is positive (or later) */
    if(tz && i==0 && x[i]==0) x[i]=1;
  }
  return nodes;
}
int main(int argc,char**argv){
  int nth = argc>1? atoi(argv[1]):1;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(scanf("%ld",&G[i][j])!=1) return 1;
  double t0=now();
  long nodes=enumerate(4.0);
  double t1=now();
  /* check norms */
  long cnt[5]={0};
  for(int v=0;v<nX;v++){ long s=0; int8_t*x=X+(size_t)v*N; for(int i=0;i<N;i++){ long a=0; for(int j=0;j<N;j++) a+=G[i][j]*x[j]; s+=a*x[i]; } if(s<0||s>4){fprintf(stderr,"bad norm\n");return 1;} cnt[s]++; }
  if(cnt[2]||cnt[1]||cnt[3]||cnt[4]!=73440){ printf("{\"extremal\":false,\"n2\":%ld,\"n4\":%ld}\n",cnt[2],cnt[4]); return 0; }
  { char*fn=getenv("MINOUT"); if(fn){FILE*fo=fopen(fn,"wb"); fwrite(X,1,(size_t)nX*N,fo); fclose(fo);} }
  int n=nX; uint32_t *b=malloc(4L*n), *beta=malloc(4L*n);
  uint32_t Gm[N]; for(int i=0;i<N;i++){Gm[i]=0; for(int j=0;j<N;j++) if(G[i][j]&1) Gm[i]|=1u<<j;}
  for(int v=0;v<n;v++){ uint32_t bb=0; for(int i=0;i<N;i++) if(X[(size_t)v*N+i]&1) bb|=1u<<i; b[v]=bb; uint32_t be=0; for(int i=0;i<N;i++) if(__builtin_popcount(Gm[i]&bb)&1) be|=1u<<i; beta[v]=be; }
  /* group by top PL bits */
  int Gn=1<<PL; int *st=calloc(Gn+1,sizeof(int));
  for(int v=0;v<n;v++) st[(b[v]>>S)+1]++;
  for(int g=0;g<Gn;g++) st[g+1]+=st[g];
  uint32_t *sb=malloc(4L*n), *sbe=malloc(4L*n); int *fill=malloc(sizeof(int)*Gn); memcpy(fill,st,sizeof(int)*Gn);
  for(int v=0;v<n;v++){int g=b[v]>>S; sb[fill[g]]=b[v]; sbe[fill[g]]=beta[v]; fill[g]++;}
  #define MAXM 4096
  long hist0[MAXM+2]={0}, histmin[MAXM+1]={0}; long sat=0, pairs_even=0;
  #pragma omp parallel num_threads(nth) reduction(+:sat,pairs_even)
  {
    uint16_t *T=calloc(TS,2); long h0[MAXM+2]={0}, hm[MAXM+1]={0};
    uint32_t *buf=malloc(4L*(1<<22)); uint32_t *lst=malloc(4L*(1<<22)); long H8[8][MAXM+2]; memset(H8,0,sizeof H8);
    #pragma omp for schedule(dynamic,4)
    for(int p=0;p<Gn;p++){
      long nb=0;
      for(int g=0;g<Gn;g++){ int h=g^p; if(h<g) continue;
        int a0=st[g],a1=st[g+1],c0=st[h],c1=st[h+1];
        for(int i=a0;i<a1;i++){ uint32_t bi=sb[i], ei=sbe[i]; int j0=(h==g)?i+1:c0;
          __m512i vb=_mm512_set1_epi32(bi), ve=_mm512_set1_epi32(ei), vm=_mm512_set1_epi32(TS-1), one=_mm512_set1_epi32(1);
          for(int j=j0;j<c1;j+=16){ int rem=c1-j; __mmask16 lm=rem>=16?0xFFFF:(__mmask16)((1u<<rem)-1);
            __m512i sj=_mm512_maskz_loadu_epi32(lm,sb+j);
            __m512i par=_mm512_and_si512(PAR32(_mm512_and_si512(ve,sj)),one);
            __mmask16 ev=_mm512_mask_cmpeq_epi32_mask(lm,par,_mm512_setzero_si512());
            __m512i c=_mm512_and_si512(_mm512_xor_si512(vb,sj),vm);
            _mm512_mask_compressstoreu_epi32(buf+nb,ev,c); nb+=__builtin_popcount(ev); } } }
      double ta=now(); pairs_even+=nb;
      long nl=0; for(long k=0;k<nb;k++){ uint32_t c=buf[k]; uint16_t m=T[c]; T[c]=m+1; lst[nl]=c; nl+=(m==0); }
      double tb=now(); tinc+=tb-ta;
      for(int i=st[p];i<st[p+1];i++){ uint32_t c=sb[i]&(TS-1); int m=T[c]; hm[m]++; T[c]=0; }
      double tc=now(); for(long k=0;k<nl;k++){ uint32_t c=lst[k]; if(T[c]>=TOPM){ _Pragma("omp critical") { if(ntop<NTOPMAX){TOP[ntop]=((uint32_t)p<<S)|c; TOPK[ntop]=T[c]; ntop++;} } } H8[k&7][T[c]]++; T[c]=0; } tscan+=now()-tc;
    }
    for(int q=0;q<8;q++) for(int m=1;m<=MAXM;m++) h0[m]+=H8[q][m];
    #pragma omp critical
    { for(int m=0;m<=MAXM;m++){hist0[m]+=h0[m]; histmin[m]+=hm[m];} }
    free(T);
  }
  double t2=now();
  printf("{\"extremal\":true,\"lines\":%d,\"nodes\":%ld,\"t_enum\":%.3f,\"t_xor\":%.3f,\"pairs_even\":%ld,\"sat\":%ld,\"hist0\":[",n,nodes,t1-t0,t2-t1,pairs_even,sat);
  int f=1; for(int m=1;m<=MAXM;m++) if(hist0[m]){printf("%s[%d,%ld]",f?"":",",m,hist0[m]);f=0;}
  printf("],\"histmin\":["); f=1; for(int m=0;m<=MAXM;m++) if(histmin[m]){printf("%s[%d,%ld]",f?"":",",m,histmin[m]);f=0;}
  printf("],\"top\":["); for(int t=0;t<ntop;t++) printf("%s[%u,%d]",t?",":"",TOP[t],TOPK[t]); printf("]}\n"); fprintf(stderr,"inc %.2f scan %.2f\n",tinc,tscan); return 0;
}
