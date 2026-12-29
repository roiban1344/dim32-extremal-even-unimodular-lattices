/* b[0..ns) are the kernel lines. For each such t the list split[t] stores
   x,z in the kernel with x+z=t. Y[x] marks outside lines y with x+y minimal.
   All these relations are found while counting within the projection fibres. */
struct pairs { unsigned n; struct { int x,z; } a[620]; };
struct words { size_t n,cap; word *a; };
static struct pairs *split;
static struct words pending[CUT];
static int ns, stride, degree[LINES];
static uint64_t *Y;
static long offsets, repaired, minfix, blocks, inner, skipped;
static double graph_time, repair_time;
static int decode[256];
static long bytesum, intersections, words64;
static long outer_hits;
static int distant(unsigned group){
    return PROJ==1 && group==CUT;
}

static int push(struct words *v,word x){
    if(v->n==v->cap){
        size_t cap=v->cap?2*v->cap:1024;
        word *p=realloc(v->a,cap*sizeof(word));
        if(!p) return 0;
        v->cap=cap; v->a=p;
    }
    v->a[v->n++]=x;
    return 1;
}

#define HM 4095
static int head[HM+1], linknext[LINES];

static int triple(int t,int i,int j,unsigned g){
    if(i<ns){
        int a=t,x=i,z=j;
        if(order32[x]>order32[a]){ int w=x; x=a; a=w; }
        if(order32[z]>order32[a]){ int w=z; z=a; a=w; }
        /* In the core all three presentations are visited.
           Else the two lines in the higher layer are unique. */
        if(g>=CORE || a==t){
            struct pairs *q=split+a;
            if(q->n>=620) return 0;
            q->a[q->n].x=x;
            q->a[q->n++].z=z;
        }
    }
    if(g>=CORE){
        uint64_t *row=Y+(size_t)t*stride;
        row[i>>6]|=UINT64_C(1)<<(i&63);
        row[j>>6]|=UINT64_C(1)<<(j&63);
        degree[i]++; degree[j]++;
    }
    return 1;
}

/* Batch the same-fibre pass. A 512-bit filter rejects most addresses
   before the exact minimal-class lookup. It is never a certificate. */
static int within(unsigned p,unsigned size){
    word bits[16]={0};
    for(int t=st[p];t<st[p+1];t++){
        word c=key[t]&(size-1);
        bits[c&15]|=1u<<((c>>4)&31);
        unsigned h=b[t]&HM;
        linknext[t]=head[h]; head[h]=t+1;
    }
    __m512i filter=_mm512_loadu_si512(bits),mask=_mm512_set1_epi32(size-1);
    int n=0;
    for(unsigned g=0;g<GN;g++){
        unsigned h=g^p;
        if(h<g || (p>=CORE && g<p)) continue;
        /* With g<h the pivot bit of g is zero. For p>=CORE the
           accepted g have a higher set bit and are in h's layer. */
        for(int i=st[g];i<st[g+1];i++){
            int start=p?st[h]:i+1;
            inner+=st[h+1]-start;
            for(int j=start;j<st[h+1];j+=16){
                if(n>=CHUNK){ count(n,0); n=0; }
                int rem=st[h+1]-j;
                __mmask16 lanes=rem>=16?65535u:(1u<<rem)-1;
                __m512i sj=_mm512_loadu_si512(key+j);
                __m512i prod=_mm512_and_si512(_mm512_set1_epi32(form[i]),sj);
                __mmask16 ev=_mm512_mask_testn_epi32_mask(lanes,_mm512_popcnt_epi32(prod),_mm512_set1_epi32(1));
                __m512i c=_mm512_and_si512(_mm512_xor_si512(_mm512_set1_epi32(key[i]),sj),mask);
                _mm512_storeu_si512(buf+n,_mm512_maskz_compress_epi32(ev,c));
                n+=__builtin_popcount(ev);
                __m512i flags=_mm512_permutexvar_epi32(c,filter);
                __m512i bit=_mm512_sllv_epi32(_mm512_set1_epi32(1),
                    _mm512_and_si512(_mm512_srli_epi32(c,4),_mm512_set1_epi32(31)));
                unsigned hits=_mm512_mask_test_epi32_mask(ev,flags,bit);
                while(hits){
                    int u=j+__builtin_ctz(hits);
                    word full=b[i]^b[u];
                    for(int l=head[full&HM];l;l=linknext[l-1]){
                        if(b[l-1]!=full) continue;
                        if(!triple(l-1,i,u,g)) return 0;
                        break;
                    }
                    hits&=hits-1;
                }
            }
        }
    }
    count(n,0);
    for(int t=st[p];t<st[p+1];t++) head[b[t]&HM]=0;
    return 1;
}

/* For fixed t, OR across all decompositions. One bit per missing
   edge, even when several third vertices witness that edge. */
static int repair(unsigned group,unsigned end){
    int lo=st[group],hi=st[end], limit=st[group<CUT?group:CUT];
    if(hi<=lo) return 1;
    int firstword=lo/64, stop=(hi+63)/64;
    _Alignas(64) uint64_t hit[(LINES+63)/64];
    _Alignas(64) uint64_t twice[(LINES+63)/64];
    int far=distant(group);
    for(int t=0;t<limit;t++){
        struct pairs *q=split+t;
        if(!q->n) continue;
        memset(hit+firstword,0,(stop-firstword)*sizeof(*hit));
        if(far) memset(twice+firstword,0,(stop-firstword)*sizeof(*twice));
        for(unsigned j=0;j<q->n;j++){
            if(q->a[j].x>=limit || q->a[j].z>=limit) continue;
            const uint64_t *x=Y+(size_t)q->a[j].x*stride;
            const uint64_t *z=Y+(size_t)q->a[j].z*stride;
            intersections++;
            words64+=stop-firstword;
            if(far){
                for(int w=firstword;w<stop;w++){
                    uint64_t add=x[w]&z[w];
                    twice[w]|=hit[w]&add;
                    hit[w]|=add;
                }
            }else{
                for(int w=firstword;w<stop;w++) hit[w]|=x[w]&z[w];
            }
        }
        uint64_t *out=far?twice:hit;
        out[firstword]&=UINT64_MAX<<(lo&63);
        if(hi&63) out[stop-1]&=(UINT64_C(1)<<(hi&63))-1;
        for(int w=firstword;w<stop;w++){
            uint64_t bits=out[w];
            while(bits){
                int y=w*64+__builtin_ctzll(bits);
                word c=b[t]^b[y];
                if(!push(&pending[(c>>S)-group],c)) return 0;
                bits&=bits-1;
                repaired++;
            }
        }
    }
    return 1;
}

/* Each nonempty colour loses a path. Store one extra unit when the
   first repair hits an empty cell, to separate the one-colour boundary. */
static void histogram(unsigned p,unsigned size,int r,int topmin){
    const __m512i lut=_mm512_broadcast_i32x4(_mm_setr_epi8(
        0,1,3,3,6,6,6,10,10,10,10,15,15,15,15,15));
    __m512i sums=_mm512_setzero_si512();
    for(unsigned o=0;o<size;o+=64){
        __m512i v=_mm512_load_si512(tab+o);
        _mm512_store_si512(tab+o,_mm512_setzero_si512());
        sums=_mm512_add_epi64(sums,_mm512_sad_epu8(v,_mm512_setzero_si512()));
        uint64_t big=_mm512_cmpgt_epu8_mask(v,_mm512_set1_epi8(15));
        __m512i code=_mm512_maskz_shuffle_epi8(~big,lut,v);
#define BIN(m) tv[m]+=__builtin_popcountll(_mm512_cmpeq_epi8_mask(code,_mm512_set1_epi8(m)))
        BIN(1); BIN(3); BIN(6); BIN(10); BIN(15);
#undef BIN
        if(big){
            _Alignas(64) uint8_t vals[64];
            _mm512_store_si512(vals,v);
            while(big){
                int i=__builtin_ctzll(big),m=vals[i],n=decode[m];
                tv[n]++;
                if(n>21 && n>=topmin) record((p<<S)|(o+i),r,n);
                big&=big-1;
            }
        }
    }
    bytesum+=_mm512_reduce_add_epi64(sums);
}

/* The first layer has one vertex colour. Only count endpoints
   with at least two intermediates, leaving C(k-2,2) pairs. */
static void far_histogram(unsigned p,unsigned size,int r,int topmin){
    __m512i sums=_mm512_setzero_si512();
    for(unsigned o=0;o<size;o+=64){
        __m512i v=_mm512_load_si512(tab+o);
        _mm512_store_si512(tab+o,_mm512_setzero_si512());
        sums=_mm512_add_epi64(sums,_mm512_sad_epu8(v,_mm512_setzero_si512()));
        uint64_t one=_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(1));
        uint64_t three=_mm512_cmpeq_epi8_mask(v,_mm512_set1_epi8(3));
        tv[6]+=__builtin_popcountll(one);
        tv[10]+=__builtin_popcountll(three);
        uint64_t more=_mm512_test_epi8_mask(v,v)&~(one|three);
        if(more){
            _Alignas(64) uint8_t vals[64];
            _mm512_store_si512(vals,v);
            while(more){
                int i=__builtin_ctzll(more), m=vals[i], n=0;
                for(int k=6;k<=23;k++) if((k-2)*(k-3)/2==m) n=k*(k-1)/2;
                tv[n]++;
                if(n>21 && n>=topmin) record((p<<S)|(o+i),r,n);
                more&=more-1;
            }
        }
    }
    bytesum+=_mm512_reduce_add_epi64(sums);
}

static int finish(void){
    long pairs=0, triples=0;
    /* All minimal cells are verified and cleared by address: 108 could
       also encode a nonminimal class. Unobserved wraps lose 256 each. */
    if(tv[0] || bytesum+620L*LINES!=writes+minfix+offsets) return 0;
    for(int k=3;k<=23;k++){
        int n=k*(k-1)/2;
        pairs+=n*tv[n];
        triples+=n*(k-2)/3*tv[n];
    }
    if(triples>648842400L || (PROJ!=1 && triples!=648842400L)) return 0;
    tv[3]+=648842400L-triples;
    pairs+=3*(648842400L-triples);
    if(1485507600L-pairs<tv[1]) return 0;
    tv[1]=1485507600L-pairs;
    return 1;
}

static int reduced(int topmin,double *gen,double *sc){
    ns=st[CUT];
    if(getenv("FPV")){
        fprintf(stderr,"layers %d",LINES-ns);
        for(unsigned a=CUT;a>CORE;a/=2) fprintf(stderr," %d",st[a]-st[a/2]);
        fprintf(stderr," %d\n",st[CORE]);
    }
    stride=(LINES+63)/64;
    Y=calloc((size_t)(ns+1)*stride,sizeof(*Y));
    split=calloc(ns+1,sizeof(*split));
    if(!Y || !split) return 0;
    for(int k=2;k<=23;k++){
        int n=k*(k-1)/2;
        for(int m=n-k+2;m<=n;m++) decode[m]=n;
    }
    /* #44 orders the lines by their reverse lexicographic absolute value. */
    for(int i=0;i<LINES;i++){
        const int8_t *v=X+i*N;
        int j=N-1;
        while(j>=0 && !v[j]) j--;
        if(j<0 || v[j]<0 || (i && cmpvec(v-N,v)>=0)) return 0;
    }
    unsigned special=(linear>>(S-16))&(GN-1);
    double start=now();
    for(unsigned group=0;group<GN;){
        unsigned width=group>=CUT?CUT:(group?group:CORE);
        unsigned end=group+width;
        if(group){
            double t=now();
            if(!repair(group,end)) return 0;
            repair_time+=now()-t;
            skipped+=(long)st[width]*(st[end]-st[group]);
        }
        int pivot=-1;
        for(unsigned step=0;step<width;step++){
            /* Reuse transformed keys for all prefixes with this pivot. */
            unsigned p=group+step;
            if(width>1){
                unsigned u=0;
                for(int i=0;i<__builtin_ctz(width);i++) u=(u<<1)|((step>>i)&1u);
                p=group+(u^(special&(width-1)));
            }
            int r=p==special ? S-1 : S-16+__builtin_ctz(p^special);
            unsigned size=p==special ? TS : TS/2;
            blocks++;
            if((p<CUT || PROJ!=1) && pivot!=r){
                for(int i=0;i<LINES;i++){
                    key[i]=swapbits(b[i],r);
                    form[i]=swapbits(beta[i],r);
                }
                pivot=r;
            }
            if(p<CUT){
                double t=now();
                if(!within(p,size)) return 0;
                graph_time+=now()-t;
            }else if(PROJ!=1){
                generate(p,size,0); generate(p,size,1);
            }
            if(group){
                double u=now();
                struct words *v=&pending[p-group];
                for(size_t j=0;j<v->n;j++){
                    unsigned idx=swapbits(v->a[j],r)&(size-1);
                    int bonus=!distant(group) && tab[idx]==0;
                    tab[idx]+=1+bonus;
                    offsets+=bonus;
                }
                if(distant(group)) outer_hits+=v->n;
                writes+=v->n;
                v->n=0;
                repair_time+=now()-u;
            }
            for(int j=st[p];j<st[p+1];j++){
                int idx=swapbits(b[j],r)&(size-1);
                minfix+=degree[j];
                if((uint8_t)(tab[idx]+degree[j])!=MINV) return 0;
                tab[idx]=0;
            }
            double u=now();
            if(distant(group)) far_histogram(p,size,r,topmin);
            else histogram(p,size,r,topmin);
            *sc+=now()-u;
        }
        if(end==CUT) first=writes;
        group=end;
    }
    long nsplit=0;
    for(int t=0;t<ns;t++) nsplit+=split[t].n;
    if(inner+outer+skipped!=(long)LINES*(LINES-1)/2) return 0;
    *gen=now()-start-*sc;
    if(getenv("FPV")) fprintf(stderr,"intersections %ld words64 %ld far %ld\n",
                              intersections,words64,outer_hits);
    if(getenv("FPV")) fprintf(stderr,
      "kernel %d inner %ld outer %ld skipped %ld splits %ld repaired %ld minfix %ld bonus %ld graph %.4f repair %.4f\n",
      ns,inner,outer,skipped,nsplit,repaired,minfix,offsets,graph_time,repair_time);
    return blocks==GN && finish();
}
