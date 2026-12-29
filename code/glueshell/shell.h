/* A glue value is an index in Disc's mixed-radix coordinates. */
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>

struct glue {
    int k, mt[32][32];
    unsigned image[14], twice;
    const uint8_t *minimum;
    const uint32_t *offset;
    const int8_t *vectors;
};

static unsigned plus(int k,unsigned x,unsigned y){
    if(k==13) return (((x&28672)+(y&28672))&28672) | ((x^y)&4095);
    return (((x&~11263u)+(y&~11263u))^((x^y)&11263u));
}

/* a/(2 sqrt(2)) is the R component. w_R = D^t a/2. The table holds
   one orientation of c, so retain every allowed sign for a. */
static int product(const struct glue *g,const int *a,int idx){
    int k=g->k;
    __m512i lo0=_mm512_setzero_si512(), hi0=lo0;
    for(int i=0;i<k;i++){
        int w=(i==k-1 ? a[k-2]+a[k-1] : a[i]-a[i+1])/2;
        __m512i ww=_mm512_set1_epi32(w);
        lo0=_mm512_add_epi32(lo0,_mm512_mullo_epi32(ww,_mm512_loadu_si512(g->mt[i])));
        hi0=_mm512_add_epi32(hi0,_mm512_mullo_epi32(ww,_mm512_loadu_si512(g->mt[i]+16)));
    }
    unsigned lo=idx<0 ? 0 : g->offset[idx], hi=idx<0 ? 1 : g->offset[idx+1];
    for(unsigned r=lo;r<hi;r++){
        __m512i x=lo0,y=hi0;
        if(idx>=0){
            const int8_t *c=g->vectors+20*(size_t)r;
            for(int i=k;i<32;i++){
                __m512i w=_mm512_set1_epi32(c[i-k]);
                x=_mm512_add_epi32(x,_mm512_mullo_epi32(w,_mm512_loadu_si512(g->mt[i])));
                y=_mm512_add_epi32(y,_mm512_mullo_epi32(w,_mm512_loadu_si512(g->mt[i]+16)));
            }
        }
        __m512i both=_mm512_or_si512(x,y);
        __m512i peak=_mm512_max_epi32(_mm512_abs_epi32(x),_mm512_abs_epi32(y));
        if(_mm512_test_epi32_mask(both,_mm512_set1_epi32(7)) ||
           _mm512_cmpgt_epi32_mask(peak,_mm512_set1_epi32(8*127)) || nX>=LINES) return 0;
        __m256i z=_mm256_set_m128i(_mm512_cvtepi32_epi8(_mm512_srai_epi32(y,3)),
                                    _mm512_cvtepi32_epi8(_mm512_srai_epi32(x,3)));
        __m256i zero=_mm256_setzero_si256();
        unsigned nz=~(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(z,zero));
        if(!nz) return 0;
        if(((unsigned)_mm256_movemask_epi8(z)>>(31-__builtin_clz(nz)))&1)
            z=_mm256_sub_epi8(zero,z);
        _mm256_storeu_si256((__m256i *)(X+32*nX++),z);
    }
    return 1;
}

static int assemble(const struct glue *g){
    int k=g->k,a[13]={0};
    X=malloc(32*LINES);
    if(!X) return 0;
    unsigned sums[8192]={0};
    uint8_t seen[32768]={0};
    if(!product(g,a,0)) return 0;  /* pure C */
    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++){
        a[i]=4;
        for(a[j]=-4;a[j]<=4;a[j]+=8) if(!product(g,a,-1)) return 0;
        a[i]=a[j]=0;
    }
    for(unsigned b=0;b<(1u<<k);b++){
        if(b) sums[b]=plus(k,sums[b&(b-1)],g->image[__builtin_ctz(b)]);
        int s=__builtin_popcount(b);
        for(int h=0;h<=1;h++) for(int t=0;t<=1;t++){
            unsigned c=sums[b];
            if(h) c=plus(k,c,g->image[k]);
            if(t) c=plus(k,c,g->twice);
            if(seen[c]++) return 0;
            if(!c) continue;
            int flip=t^(s&1);
            int q=h ? k+8*flip : (b ? 4*s : 16);
            int total=q+g->minimum[c];
            if(total<32) return 0;
            if(total>32) continue;
            if(h){
                for(int i=0;i<k;i++) a[i]=(b>>i)&1 ? -1 : 1;
                if(!flip){
                    if(!product(g,a,c)) return 0;
                }else for(int i=0;i<k;i++){
                    a[i]*=-3;
                    if(!product(g,a,c)) return 0;
                    a[i]/=-3;
                }
            }else if(!b){
                memset(a,0,sizeof a);
                for(int i=0;i<k;i++){
                    for(a[i]=-4;a[i]<=4;a[i]+=8) if(!product(g,a,c)) return 0;
                    a[i]=0;
                }
            }else{
                for(unsigned neg=b;;neg=(neg-1)&b){
                    if(__builtin_parity(neg)==t){
                        for(int i=0;i<k;i++) a[i]=((b>>i)&1) ? (((neg>>i)&1)?-2:2) : 0;
                        if(!product(g,a,c)) return 0;
                    }
                    if(!neg) break;
                }
            }
        }
    }
    if(nX!=LINES) return 0;
    qsort(X,nX,N,cmp32);
    for(int i=1;i<nX;i++) if(!memcmp(X+i*N,X+(i-1)*N,N)) return 0;
    return 1;
}

static int read_table(const uint8_t *data,size_t bytes){
    struct glue g;
    unsigned tag;
    if(scanf("%d",&g.k)!=1 || (g.k!=12 && g.k!=13)) return 0;
    unsigned size=1u<<(g.k+2);
    size_t header=32+size+4*(size+1);
    if(bytes<header) return 0;
    for(int i=0;i<32;i++) if(scanf("%u",&tag)!=1 || data[i]!=tag) return 0;
    for(int i=0;i<=g.k;i++)
        if(scanf("%u",&g.image[i])!=1 || g.image[i]>=size) return 0;
    g.twice=plus(g.k,g.image[0],g.image[0]);
    for(int i=0;i<32;i++) for(int j=0;j<32;j++){
        int v;
        if(scanf("%d",&v)!=1 || v < -65536 || v>65536) return 0;
        g.mt[i][j]=v;
    }
    g.minimum=data+32;
    g.offset=(const uint32_t *)(data+32+size);
    g.vectors=(const int8_t *)(data+header);
    if(g.offset[0] || header+20*(size_t)g.offset[size]!=bytes) return 0;
    for(unsigned i=0;i<size;i++) if(g.offset[i]>g.offset[i+1]) return 0;
    return assemble(&g);
}

static int glue_shell(const char *path){
    int fd=open(path,O_RDONLY);
    if(fd<0) return 0;
    struct stat stbuf;
    if(fstat(fd,&stbuf) || stbuf.st_size<=0){ close(fd); return 0; }
    size_t n=stbuf.st_size;
    void *p=mmap(NULL,n,PROT_READ,MAP_PRIVATE,fd,0);
    close(fd);
    if(p==MAP_FAILED) return 0;
    int ok=read_table(p,n);
    munmap(p,n);
    return ok;
}
