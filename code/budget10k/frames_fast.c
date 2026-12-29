/* 極値 32 次元。絶対内積 2 の疎な隣接関係と、同型候補を選ぶための色。 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#if defined(__AVX512F__)
#include <immintrin.h>
#endif

enum { N=32, H=1<<18, INDEX_BITS=17, INDEX_MASK=(1<<INDEX_BITS)-1, TAG_MASK=(1<<14)-1 };
#define FACTOR 2654435761u
static unsigned bucket(uint32_t x) { return (x*FACTOR) >> 14; }

/* head は index32 と pairs32 の間だけで使う。-1 が空、ほかは下位 17
   ビットに先頭の添字。単独なら上の 14 ビットに乗算結果の残りを入れ、
   衝突なら最上位ビットを立て、照合時に連結リストを必ず調べる。
   17 ビットに収まらない配列では従来の添字をそのまま格納する。 */
static inline int first(int h,int n){
    return h==-1 || n>INDEX_MASK+1 ? h : h&INDEX_MASK;
}

void index32(int n, const int8_t *v, uint32_t *bits, int *head, int *next) {
    for(int j=0;j<H;j++) head[j]=-1;
    for(int i=0;i<n;i++){
        uint32_t u=0;
        for(int j=0;j<N;j++) u|=(uint32_t)(v[i*N+j]&1)<<j;
        bits[i]=u;
        unsigned b=bucket(u);
        next[i]=first(head[b],n);
        uint32_t tag=next[i]<0 ? ((u*FACTOR&TAG_MASK)<<INDEX_BITS) : UINT32_C(0x80000000);
        head[b]=n>INDEX_MASK+1 ? i : (int)(tag|(unsigned)i);
    }
}

static inline int lookup(int n,uint32_t w,const uint32_t *bits,const int *head,const int *next){
    for(int j=first(head[bucket(w)],n);j>=0;j=next[j])
        if(bits[j]==w) return j;
    return -1;
}

int pairs32(int n, uint32_t x, const uint32_t *bits, const int *head,
            const int *next, int *out) {
    int k=0,i=0;
#if defined(__AVX512F__)
    if(n<=INDEX_MASK+1) for(;i+16<=n;i+=16){
        __m512i a=_mm512_loadu_si512(bits+i);
        __m512i b=_mm512_xor_si512(a,_mm512_set1_epi32((int)x));
        __m512i h=_mm512_mullo_epi32(b,_mm512_set1_epi32((int)FACTOR));
        __m512i slot=_mm512_srli_epi32(h,14);
        unsigned mask=_mm512_cmplt_epu32_mask(a,b);
        __m512i pos=_mm512_mask_i32gather_epi32(_mm512_set1_epi32(-1),mask,slot,head,4);
        /* 空とマスク外は tag=32767、goal は最大 16383。 */
        __m512i tag=_mm512_srli_epi32(pos,INDEX_BITS);
        __m512i goal=_mm512_and_si512(h,_mm512_set1_epi32(TAG_MASK));
        unsigned hits=_mm512_cmpeq_epi32_mask(tag,goal)
                    | _mm512_cmplt_epi32_mask(pos,_mm512_set1_epi32(-1));
        while(hits){
            int l=i+__builtin_ctz(hits);
            int j=lookup(n,bits[l]^x,bits,head,next);
            if(j>=0){ out[2*k]=l; out[2*k+1]=j; k++; }
            hits&=hits-1;
        }
    }
#endif
    for(;i<n;i++){
        uint32_t w=bits[i]^x;
        if(bits[i]>=w) continue;
        int j=lookup(n,w,bits,head,next);
        if(j>=0){ out[2*k]=i; out[2*k+1]=j; k++; }
    }
    return k;
}

/* v は int8、各係数は int16。32 項の積和は符号付き 32 ビットに収まる。 */
int perpendicular(int n, int k, const int8_t *v, const int16_t *eg, int *idx) {
    int t=0;
    for(int i=0;i<n;i++){
        int a=0;
        for(;a<k;a++){
            int dot=0;
            for(int j=0;j<N;j++) dot+=v[N*i+j]*eg[N*a+j];
            if(dot) break;
        }
        if(a==k) idx[t++]=i;
    }
    return t;
}

#if defined(__AVX512BW__)
/* 16 本ごとに 2 座標ずつ並べた直線。各レーンが 1 本の直線を担当。
   32*128*32768 以下。残った添字は入力順で返す。 */
int perpendicular16(int n, int k, const int8_t *v, const int16_t *eg, int *idx) {
    int t=0;
    if(n%16) return -1;
    for(int i=0;i<n;i+=16){
        unsigned mask=65535;
        for(int a=0;a<k && mask;a++){
            __m512i sum=_mm512_setzero_si512();
            for(int j=0;j<N;j+=2){
                int pair;
                memcpy(&pair,eg+N*a+j,4);
                __m256i x=_mm256_loadu_si256((const __m256i *)(v+N*i+16*j));
                __m512i prod=_mm512_madd_epi16(_mm512_cvtepi8_epi16(x),_mm512_set1_epi32(pair));
                sum=_mm512_add_epi32(sum,prod);
            }
            mask&=_mm512_cmpeq_epi32_mask(sum,_mm512_setzero_si512());
        }
        while(mask){ idx[t++]=i+__builtin_ctz(mask); mask&=mask-1; }
    }
    return t;
}
#endif

static uint64_t mix(uint64_t x) {
    x=(x^(x>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    x=(x^(x>>27))*UINT64_C(0x94d049bb133111eb);
    return x^(x>>31);
}

/* A は符号を一方に限った直線の Gram。頂点 i から内積 +2 の隣接点を
   選ぶ符号は一意。そこで正の三角形になる順序付きの 2 辺を数える。 */
int signature(int n, const int8_t *A, int *sig, uint64_t *labels) {
    if(n<1 || n>4096) return -1;
    int adj[4096], sign[4096];
    uint64_t old[4096];
    int *neighbors=malloc((size_t)n*n*sizeof(int));
    if(!neighbors) return -1;
    for(int i=0;i<n;i++){
        const int8_t *r=A+i*n;
        int d1=0,d2=0,t=0;
        int col=0;
#if defined(__AVX512BW__)
        for(;col+64<=n;col+=64){
            __m512i m=_mm512_abs_epi8(_mm512_loadu_si512(r+col));
            d1+=__builtin_popcountll(_mm512_cmpeq_epi8_mask(m,_mm512_set1_epi8(1)));
            uint64_t hit=_mm512_cmpeq_epi8_mask(m,_mm512_set1_epi8(2));
            while(hit){
                int j=col+__builtin_ctzll(hit);
                adj[d2]=j; sign[d2++]=r[j]/2; hit&=hit-1;
            }
        }
#endif
        for(int j=col;j<n;j++){
            int a=r[j];
            d1+=abs(a)==1;
            if(abs(a)==2){ adj[d2]=j; sign[d2++]=a/2; }
        }
        for(int j=0;j<d2;j++)
            for(int h=0;h<j;h++)
                t+=2*(A[adj[j]*n+adj[h]]==2*sign[j]*sign[h]);
        memcpy(neighbors+n*i,adj,d2*sizeof(int));
        sig[3*i]=d1; sig[3*i+1]=d2; sig[3*i+2]=t;
        labels[i]=mix(((uint64_t)d1<<40)+((uint64_t)d2<<24)+t);
    }
    /* 色は候補を絞るだけ。最後に Python 側で整数の等長写像を確認する。 */
    for(int s=0;s<2;s++){
        memcpy(old,labels,n*sizeof(*old));
        for(int i=0;i<n;i++){
            uint64_t a=0;
            for(int j=0;j<sig[3*i+1];j++)
                a+=old[neighbors[i*n+j]];
            labels[i]=mix(old[i]+mix(a));
        }
    }
    free(neighbors);
    return 0;
}

/* 基底候補の色と符号付き Gram が一致する像を探索する。上限を超えたら
   既存の探索へ戻す。最初の候補が格子全体に延長できない場合は続きから。 */
int match(int n,int dim,const int8_t *A,const uint64_t *lab,
          const int8_t *want,const uint64_t *wl,int *choice,int *cursor) {
    int t=cursor[dim], tested=0;
    while(t>=0){
        if(cursor[t]>=2*n){ cursor[t--]=0; continue; }
        int c=cursor[t]++, i=c/2;
        if(lab[i]!=wl[t]) continue;
        if(++tested>20000) return 0;
        int j=0;
        for(;j<t;j++){
            int p=choice[j];
            int v=A[i*n+p/2];
            if((c^p)&1) v=-v;
            if(v!=want[t*dim+j]) break;
        }
        if(j!=t) continue;
        choice[t++]=c;
        if(t==dim){ cursor[dim]=dim-1; return 1; }
    }
    return 0;
}
