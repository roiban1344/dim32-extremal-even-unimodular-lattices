/* Q060: 二色で対の一部の加算を省く実験。PR 44 の列挙・入出力を共有する。
   gcc -O3 -march=native fp2color.c -lm -o fp2color
   -DALL_PAIRS を指定すると、同じ基底・同じ対の順序で全対を加算する対照。
   -DTRIALITY は D4 の三対性を使って m=3 の一部も省く追加実験。 */
#if !defined(__AVX512VPOPCNTDQ__) || !defined(__AVX512BW__)
#include "../enum-trivial/fp32v3.c"
#else
#ifndef CHUNK
#define CHUNK 2048
#endif
#define main pr44_main
#include "../enum-trivial/fp32v3.c"
#undef main
#if PL < 8 || PL > 15
#error "PL must be 8..15"
#endif
typedef uint32_t word;
#define GN (1u << PL)
#define LINES 73440
static word basis[N], dual[N], linear;
static word b[LINES], beta[LINES], key[LINES+16], form[LINES];
static int st[GN+1];
static _Alignas(64) uint8_t tab[TS];
/* 生成の末尾は最大 31 語超過。再圧縮は末尾からさらに 15 語先まで触る。 */
static _Alignas(64) word buf[CHUNK+48];
static long tv[256], nz, writes, first;
#ifndef ALL_PAIRS
static _Alignas(64) uint64_t active[TS/64];
#ifdef TRIALITY
static uint8_t before[TS];
static long odd4[4];
static int length[256];
#endif
#endif
#ifdef PROFILE
static double tc;
#endif
struct frame { word id; int m; };
static struct frame *top;
static size_t ntop, capacity;

static int compare(const void *a, const void *b){
  word i=((const struct frame*)a)->id, j=((const struct frame*)b)->id;
  return (i>j)-(i<j);
}

static int parity(word x){ return __builtin_parity(x); }
static word flip(word x){ return (x>>16)|(x<<16); }

/* G mod 2 の交代形式に関する双曲対を作る。basis[i] は元の基底での
   列ベクトル、dual[i] は G basis[i]。i と i+16 が対をなす。 */
static int prepare(void){
  for(int i=0;i<N;i++){
    basis[i]=1u<<i;
    for(int j=0;j<N;j++) dual[i]|=(word)(G[j][i]&1)<<j;
  }
  for(int i=0;i<16;i++){
    int j=i+1;
    while(j<N && !parity(dual[i]&basis[j])) j++;
    if(j==N) return 0;
    int k=i+16;
    word t=basis[j]; basis[j]=basis[k]; basis[k]=t;
    t=dual[j]; dual[j]=dual[k]; dual[k]=t;
    /* 先に選んだ対の後半は既に直交している。 */
    for(j=i+1;j<N;j++) if(j!=k){
      if(parity(dual[i]&basis[j])){ basis[j]^=basis[k]; dual[j]^=dual[k]; }
      if(parity(dual[k]&basis[j])){ basis[j]^=basis[i]; dual[j]^=dual[i]; }
    }
  }
  /* g の上位 2 ビットで作る分割の偏りを避ける。シンプレクティック
     基底の片方の列加算に、相手側の逆転置を組み合わせる。 */
  for(int i=0;i<14;i++){
    int k=14+(i&1);
    basis[k]^=basis[i]; dual[k]^=dual[i];
    basis[i+16]^=basis[k+16]; dual[i+16]^=dual[k+16];
  }
  /* q(y)=Q(y)/2 mod 2 は上下半分の内積と線形項の和。 */
  for(int i=0;i<N;i++){
    unsigned norm=0;
    for(word u=basis[i];u;u&=u-1)
      for(word v=basis[i];v;v&=v-1)
        norm+=(unsigned)G[__builtin_ctz(u)][__builtin_ctz(v)];
    linear|=((norm>>1)&1u)<<i;
  }
  word y[LINES];
  for(int v=0;v<LINES;v++){
    word x=0, a=0;
    for(int i=0;i<N;i++) x|=(word)(X[v*N+i]&1)<<i;
    for(int i=0;i<N;i++) a|=(word)parity(x&dual[i])<<i;
    y[v]=flip(a);
    st[(y[v]>>S)+1]++;
  }
  int fill[GN];
  for(unsigned g=0;g<GN;g++){ st[g+1]+=st[g]; fill[g]=st[g]; }
  for(int v=0;v<LINES;v++){
    int j=fill[y[v]>>S]++;
    b[j]=y[v]; beta[j]=flip(y[v]);
  }
  return 1;
}

static word swapbits(word x,int r){
  word d=((x>>r)^(x>>(S-1)))&1;
  return x^(d<<r)^(d<<(S-1));
}

static void record(word y,int r,int m){
  if(r!=S-1){
    y=swapbits(y,r);
    if(parity(((y>>16)&y)^(linear&y))) y^=1u<<r;
  }
  word x=0;
  for(;y;y&=y-1) x^=basis[__builtin_ctz(y)];
  if(ntop==capacity){
    capacity=capacity?2*capacity:4096;
    top=realloc(top,sizeof(*top)*capacity);
    if(!top){ perror("top"); exit(1); }
  }
  top[ntop++]=(struct frame){x,m};
}

__attribute__((noinline)) static void count(int n, int second){
#ifdef ALL_PAIRS
  (void)second;
#else
  if(second){
    /* 偶対から該当ビットが立ったものを 16 件ずつ同じバッファに詰め直す。
       tail<=i。最後の端数は gather 前に無効な添字を消す。 */
    int tail=0;
    for(int i=0;i<n;i+=16){
      __mmask16 valid=n-i<16 ? (1u<<(n-i))-1 : 65535u;
      __m512i c=_mm512_maskz_load_epi32(valid,buf+i);
      __m512i idx=_mm512_srli_epi32(c,5);
      __m512i w=_mm512_i32gather_epi32(idx,active,4);
      __m512i bit=_mm512_sllv_epi32(_mm512_set1_epi32(1),_mm512_and_si512(c,_mm512_set1_epi32(31)));
      __mmask16 hits=_mm512_test_epi32_mask(w,bit);
      hits&=valid;
      _mm512_storeu_si512(buf+tail,_mm512_maskz_compress_epi32(hits,c));
      tail+=__builtin_popcount(hits);
    }
    n=tail;
  }
#endif
#ifdef PROFILE
  double t=now();
#endif
  writes+=n;
  int k=0;
  for(;k+8<=n;k+=8){
#if PFD>0
    if(k+PFD<n) __builtin_prefetch(tab+buf[k+PFD]);
#endif
    tab[buf[k]]++;   tab[buf[k+1]]++;
    tab[buf[k+2]]++; tab[buf[k+3]]++;
    tab[buf[k+4]]++; tab[buf[k+5]]++;
    tab[buf[k+6]]++; tab[buf[k+7]]++;
  }
  for(;k<n;k++) tab[buf[k]]++;
#ifdef PROFILE
  tc+=now()-t;
#endif
}

/* 内積が偶数のレーンだけを圧縮。末尾の読出しには key の余白 16 語、
   2 回の全幅ストアには buf の余白 32 語を確保する。 */
static inline int append(int n, int i, __m512i sj, __mmask16 lanes, __m512i mask){
  __m512i e=_mm512_and_si512(_mm512_set1_epi32(form[i]),sj);
  __mmask16 ev=_mm512_mask_testn_epi32_mask(lanes,_mm512_popcnt_epi32(e),_mm512_set1_epi32(1));
  __m512i c=_mm512_and_si512(_mm512_xor_si512(_mm512_set1_epi32(key[i]),sj),mask);
  _mm512_storeu_si512(buf+n,_mm512_maskz_compress_epi32(ev,c));
  return n+__builtin_popcount(ev);
}

/* p の最上位の 1 が g で 0 なら g<h。該当ビットを飛ばして列挙する。p=0 は同じ区画内の上三角だけ。 */
static inline __attribute__((always_inline)) void generate(unsigned p, unsigned size, int second){
  __m512i mask=_mm512_set1_epi32(size-1);
  int n=0;
  if(p==0){
    for(unsigned g=second*GN/2;g<(second+1u)*GN/2;g++)
      for(int i=st[g];i<st[g+1];i++)
        for(int j=i+1;j<st[g+1];j+=16){
          if(n>=CHUNK){ count(n,second); n=0; }
          int rem=st[g+1]-j;
          n=append(n,i,_mm512_loadu_si512(key+j),rem>=16?65535u:(1u<<rem)-1,mask);
        }
  }else{
    unsigned bit=1u << (31-__builtin_clz(p));
    /* f(g) = g[color] XOR (p[color] AND g[bit]) は f(p)=0。
       g[bit]=0 の代表だけを使うので、g[color] がそのまま辺の色になる。 */
    unsigned color=bit==GN/2 ? GN/4 : GN/2;
    unsigned skip=bit|color, offset=second*color;
    for(unsigned u=0;u<GN;u=(u+1+skip)&~skip){
      unsigned g=u|offset;
      unsigned h=g^p;
      int a=st[g], end=st[g+1], stop=st[h+1];
      for(int j=st[h];j<stop;j+=16){
        __m512i sj=_mm512_loadu_si512(key+j);
        unsigned lanes=stop-j>=16 ? 65535u : (1u<<(stop-j))-1;
        int i=a;
        for(;i+2<=end;i+=2){
          if(n>=CHUNK){ count(n,second); n=0; }
          n=append(n,i,sj,lanes,mask);
          n=append(n,i+1,sj,lanes,mask);
        }
        if(i<end){
          if(n>=CHUNK){ count(n,second); n=0; }
          n=append(n,i,sj,lanes,mask);
        }
      }
    }
  }
  count(n,second);
}


#ifndef ALL_PAIRS
/* 最短類は二色の議論の対象外なので、必ず両方を加算する。 */
static void mark(unsigned p,unsigned size){
  int cutoff=2;
#ifdef TRIALITY
  if(p>=GN/4) memcpy(before,tab,size);
  if(p>=GN/2) cutoff=3;
#endif
  for(unsigned o=0;o<size;o+=64)
    active[o/64]=_mm512_cmpgt_epu8_mask(_mm512_load_si512(tab+o),_mm512_set1_epi8(cutoff));
  for(int i=st[p];i<st[p+1];i++){
    word j=key[i]&(size-1);
    active[j/64]|=UINT64_C(1)<<(j%64);
  }
}

#endif

/* PR 44 の AVX-512 経路の top は 21 以下を含めない。 */
static void scan(unsigned p,unsigned size,int r,int topmin){
  for(unsigned o=0;o<size;o+=64){
    __m512i v=_mm512_load_si512(tab+o);
    _mm512_store_si512(tab+o,_mm512_setzero_si512());
#if defined(TRIALITY) && !defined(ALL_PAIRS)
    unsigned group=p/(GN/4);
    if(group){
      /* ab=C(k,2)-m。同一の D4 が非零の各射影に 1 回ずつ寄与する。 */
      uint64_t more=_mm512_cmpgt_epu8_mask(v,_mm512_set1_epi8(5));
      while(more){
        int t=__builtin_ctzll(more);
        int n=((const uint8_t*)&v)[t], k=length[n], m=before[o+t];
        if(k>=4) odd4[group]+=(n-m)*(m-k+2)/3;
        more&=more-1;
      }
    }
#endif
    nz+=__builtin_popcountll(_mm512_test_epi8_mask(v,v));
#define BIN(m) tv[m]+=__builtin_popcountll(_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(m)))
    BIN(1); BIN(2); BIN(3); BIN(6); BIN(10); BIN(15);
#undef BIN
    __mmask64 big=_mm512_cmpgt_epu8_mask(v,_mm512_set1_epi8(15));
    if(big){
      _Alignas(64) uint8_t vals[64];
      _mm512_store_si512(vals,v);
      do{
        int t=__builtin_ctzll(big), m=vals[t];
        if(m>15) tv[m]++;
        if(m>21 && m>=topmin && m!=MINV) record((p<<S)|(o+t),r,m);
        big&=big-1;
      }while(big);
    }
  }
}
int main(int argc,char**argv){
  (void)argc;(void)argv;
  int topmin=getenv("TOPMIN")?atoi(getenv("TOPMIN")):66;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(scanf("%ld",&G[i][j])!=1) return 1;
  double t0=now();
  int tries=getenv("ENUMRED")?atoi(getenv("ENUMRED")):10, sel=tries>0?select_basis(tries):0;
  long nodes=enumerate(4.0);
  if(sel && unselect()){ fprintf(stderr,"minimal vector outside int8 in the input basis\n"); return 1; }
  double t1=now();
  long cnt[5]={0};
  for(int v=0;v<nX;v++){ long s=0; int8_t*x=X+(size_t)v*N; for(int i=0;i<N;i++){ long a=0; for(int j=0;j<N;j++) a+=G[i][j]*x[j]; s+=a*x[i]; } if(s<0||s>4){fprintf(stderr,"bad norm\n");return 1;} cnt[s]++; }
  if(cnt[2]||cnt[1]||cnt[3]||cnt[4]!=73440){ printf("{\"extremal\":false,\"n2\":%ld,\"n4\":%ld}\n",cnt[2],cnt[4]); return 0; }
  const char *path=getenv("MINOUT");
  if(path){
    FILE *fo=fopen(path,"wb");
    if(!fo){ perror(path); return 1; }
    size_t bytes=(size_t)nX*N, written=fwrite(X,1,bytes,fo);
    if(fclose(fo) || written!=bytes){ perror(path); return 1; }
  }
  int n=nX;
  double tgen=0,tsc=0;
  if(n!=LINES || !prepare()) return 2;
  /* p の各ビットと対応する線形項が異なる位置 r なら、y_r を反転すると
     q が反転する。q=0 だけを数えるのでそのビットを省ける。 */
#if defined(TRIALITY) && !defined(ALL_PAIRS)
  for(int q=0;q<NTRI;q++) length[TRI[q]]=q+2;
#endif
  unsigned special=(linear>>(S-16))&(GN-1);
  for(int k=0;k<=PL;k++){
    int r=k==PL ? S-1 : S-16+k;
    unsigned size=k==PL ? TS : TS/2;
    for(int i=0;i<n;i++){
      key[i]=swapbits(b[i],r);
      form[i]=swapbits(beta[i],r);
    }
    /* d=p XOR special の最下位の 1 で分類。k=PL は d=0 だけ。 */
    for(unsigned d=k==PL ? 0 : 1u<<k;d<GN;d+=2u<<k){
      unsigned p=d^special;
      double t=now();
      long start=writes;
      generate(p,size,0);
      first+=writes-start;
#ifndef ALL_PAIRS
      mark(p,size);
#endif
      generate(p,size,1);
      double u=now();
      scan(p,size,r,topmin);
      tgen+=u-t; tsc+=now()-u;
    }
  }
  if(ntop) qsort(top,ntop,sizeof(*top),compare);

  /* 620=108+2*256。実際に足した個数との照合で、中間値の周回も検出する。 */
  long known=tv[1]+tv[2]+tv[MINV], total=tv[1]+2*tv[2]+620L*n;
  for(int q=1;q<NTRI;q++){
    known+=tv[TRI[q]];
    total+=TRI[q]*tv[TRI[q]];
  }
  if(tv[MINV]!=n || nz!=known || total!=writes){
    fprintf(stderr,"check failed: possible counter overflow\n");
    return 2;
  }
#ifdef ALL_PAIRS
  if(tv[2] || writes!=1531040400L) return 2;
  long *hist0=tv;
  hist0[MINV]=0;
#else
  /* m=2 は 2+2 のみ。m=0,1 で未確定な k=2,3 は F2,F3 から補う。 */
  long hist0[MAXM]={0}, f2=1485507600L, f3=648842400L;
  tv[6]+=tv[2];
#ifdef TRIALITY
  /* 射影 10,11 の不足分は k=4, m=3。表では 3 のままなので移す。 */
  for(int group=2;group<4;group++){
    long missed=odd4[1]-odd4[group];
    if(missed<0 || missed>tv[3]) return 2;
    tv[3]-=missed;
    tv[6]+=missed;
  }
#endif
  for(int q=2;q<NTRI;q++){
    int k=q+2, m=TRI[q];
    hist0[m]=tv[m];
    f2-=m*tv[m];
    f3-=(m*(k-2)/3)*tv[m];
  }
  hist0[3]=f3;
  hist0[1]=f2-3*f3;
  if(hist0[3]<tv[3] || hist0[1]<0) return 2;
#endif
  long pairs_even=1485507600L+620L*n;
  double t2=now();
  printf("{\"extremal\":true,\"lines\":%d,\"nodes\":%ld,\"t_enum\":%.3f,\"t_xor\":%.3f,\"pairs_even\":%ld,\"sat\":0,\"hist0\":[",n,nodes,t1-t0,t2-t1,pairs_even);
  int f=1; for(int m=1;m<MAXM;m++) if(hist0[m]){printf("%s[%d,%ld]",f?"":",",m,hist0[m]);f=0;}
  printf("],\"histmin\":[[620,%d]],\"top\":[",n);
  for(size_t t=0;t<ntop;t++) printf("%s[%u,%d]",t?",":"",top[t].id,top[t].m);
  printf("]}\n");
  if(getenv("FPV")){
    fprintf(stderr,"gen+count %.3f scan %.3f first %ld second %ld writes %ld",
            tgen,tsc,first,writes-first,writes);
#ifdef PROFILE
    fprintf(stderr," count(timer) %.3f",tc);
#endif
#if defined(TRIALITY) && !defined(ALL_PAIRS)
    fprintf(stderr," odd4 %ld %ld %ld",odd4[1],odd4[2],odd4[3]);
#endif
    fputc('\n',stderr);
  }
  return 0;
}
#endif
