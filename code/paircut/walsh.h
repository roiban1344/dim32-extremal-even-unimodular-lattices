/* Direct shortest-shell Walsh transform. All arithmetic on the spectrum
   is modulo 65536. One SIMD lane per assignment of the five free bits. */
#define B (1u<<13)
typedef __m512i vec;
#define ADD _mm512_add_epi16
#define SUB _mm512_sub_epi16
static vec scatter[2*B], work[2][B], signs[64];
static word line[LINES], dest[2*B], bound[LINES+2];
static uint8_t index6[LINES];
static word lane(unsigned l){ return ((l&3)<<14)|((l>>2)<<29); }
static int singular(word y){ return !parity(((y>>16)&y)^(linear&y)); }

#define PAIR(x,y) do{vec tmp=SUB(x,y); x=ADD(x,y); y=tmp;}while(0)
static inline void radix8(vec *a, unsigned d){
    vec x0=a[0], x1=a[d], x2=a[2*d], x3=a[3*d];
    vec x4=a[4*d], x5=a[5*d], x6=a[6*d], x7=a[7*d];
    PAIR(x0,x1); PAIR(x2,x3); PAIR(x4,x5); PAIR(x6,x7);
    PAIR(x0,x2); PAIR(x1,x3); PAIR(x4,x6); PAIR(x5,x7);
    PAIR(x0,x4); PAIR(x1,x5); PAIR(x2,x6); PAIR(x3,x7);
    a[0]=x0; a[d]=x1; a[2*d]=x2; a[3*d]=x3;
    a[4*d]=x4; a[5*d]=x5; a[6*d]=x6; a[7*d]=x7;
}
static void transform(vec *a,unsigned n){
    for(unsigned d=1;d<B/2;d*=8)
        for(unsigned i=0;i<n;i+=8*d)
            for(unsigned j=0;j<d;j++) radix8(a+i+j,d);
    if(n==B) for(unsigned i=0;i<B/2;i++) PAIR(a[i],a[i+B/2]);
}
static unsigned expand13(unsigned x,unsigned pivot){
    if(!pivot) return x;
    return x+(x&-pivot);
}

/* H fixes bits 16..28. Writing y=(H,u,l,v), q(y)=M.v+q(H,u,l,0).
   When M!=0, pair input x with x^M, and remove one output bit. */
static void fold(unsigned M,unsigned p,unsigned *neg){
    for(unsigned i=0;i<(M?B/2:B);i++){
        unsigned x=expand13(i,p);
        vec a=scatter[x],b=scatter[x+B];
        vec s=ADD(a,b),d=SUB(a,b);
        if(M){
            vec c=scatter[x^M],e=scatter[(x^M)+B];
            vec f=ADD(c,e),g=SUB(c,e);
            s=ADD(s,_mm512_mask_sub_epi16(f,neg[0],_mm512_setzero_si512(),f));
            d=ADD(d,_mm512_mask_sub_epi16(g,neg[1],_mm512_setzero_si512(),g));
        }
        work[0][i]=s; work[1][i]=d;
    }
}

static long freq[256];
static int collect(unsigned n,word prefix,unsigned M,unsigned p,unsigned neg,vec *a,int topmin){
    vec tally[7]={0},one=_mm512_set1_epi16(1);
    unsigned use=M?~0u:~neg, bad=0;
    for(unsigned i=0;i<n;i++){
        vec v=_mm512_maskz_add_epi16(use,a[i],_mm512_set1_epi16(288));
        bad|=_mm512_test_epi16_mask(v,_mm512_set1_epi16(255));
        for(int j=1;j<=7;j++){
            unsigned m=_mm512_cmpeq_epi16_mask(v,_mm512_set1_epi16(256*j));
            tally[j-1]=_mm512_mask_add_epi16(tally[j-1],m,tally[j-1],one);
        }
        unsigned big=_mm512_cmpge_epu16_mask(v,_mm512_set1_epi16(8*256));
        if(big){
            _Alignas(64) uint16_t vals[32];
            _mm512_store_si512(vals,v);
            while(big){
                unsigned l=__builtin_ctz(big),k=vals[l]>>8;
                freq[k]++;
                if(k>=24 || (int)(k*(k-1)/2)>=topmin){
                    word y=prefix|lane(l)|expand13(i,p);
                    if(!singular(y)) y|=p;
                    if(k<=23) record(y,S-1,k*(k-1)/2);
                    else if(k!=40 && (k!=32 || y)) return 0;
                }
                big&=big-1;
            }
        }
    }
    for(int j=1;j<=7;j++){
        _Alignas(64) uint16_t vals[32];
        _mm512_store_si512(vals,tally[j-1]);
        for(int l=0;l<32;l++) freq[j]+=vals[l];
    }
    return !bad;
}

static int reduced(int topmin,double *gen,double *sc){
    for(unsigned j=0;j<64;j++){
        _Alignas(64) short v[32];
        for(unsigned l=0;l<32;l++) v[l]=(parity(j&l)^(j>>5))?-1:1;
        signs[j]=_mm512_load_si512(v);
    }
    /* Sort rows by length once, then use fixed trip counts for the common
       lengths. bound[d+1] is the first row of length d after scatter. */
    unsigned counts[2*B]={0},start[2*B];
    for(int i=0;i<LINES;i++) counts[beta[i]%(2*B)]++;
    for(unsigned i=0;i<2*B;i++) bound[counts[i]+1]++;
    for(unsigned i=1;i<=LINES+1;i++) bound[i]+=bound[i-1];
    for(unsigned i=0;i<2*B;i++) dest[--bound[counts[i]+1]]=i;

    unsigned total=0;
    for(unsigned i=0;i<2*B;i++){
        start[dest[i]]=total;
        total+=counts[dest[i]];
    }
    for(int i=0;i<LINES;i++){
        word f=beta[i],x=f%(2*B),l=((f>>14)&3)|((f>>27)&28);
        line[start[x]++]=l|(((f>>16)&(B-1))<<5);
    }
    double prep=0,wht=0;
    for(unsigned h=0;h<B;h++){
        double start=now();
        /* 5-bit sign pattern index and 1 parity bit for the prefix. */
        for(int i=0;i<LINES;i+=16){
            vec z=_mm512_loadu_si512(line+i);
            vec t=_mm512_popcnt_epi32(_mm512_and_si512(z,_mm512_set1_epi32(h<<5)));
            vec v=_mm512_or_si512(_mm512_and_si512(z,_mm512_set1_epi32(31)),_mm512_slli_epi32(t,5));
            _mm_storeu_si128((__m128i*)(index6+i),_mm512_cvtepi32_epi8(_mm512_and_si512(v,_mm512_set1_epi32(63))));
        }
        unsigned at=0;
#define GROUP(d) do{ \
    for(unsigned i=bound[d+1];i<bound[d+2];i++){ \
        vec v=_mm512_setzero_si512(); \
        for(int j=0;j<d;j++) v=ADD(v,signs[index6[at++]]); \
        scatter[dest[i]]=v; \
    } \
}while(0)
        GROUP(0); GROUP(1); GROUP(2); GROUP(3); GROUP(4); GROUP(5);
        GROUP(6); GROUP(7); GROUP(8); GROUP(9); GROUP(10); GROUP(11);
        GROUP(12); GROUP(13); GROUP(14); GROUP(15);
#undef GROUP
        for(unsigned i=bound[17];i<2*B;i++){
            vec v=_mm512_setzero_si512();
            for(unsigned j=0;j<counts[dest[i]];j++) v=ADD(v,signs[index6[at++]]);
            scatter[dest[i]]=v;
        }
        unsigned M=(h^linear)&(B-1),p=M&-M,n=M?B/2:B,neg[2]={0};
        for(unsigned u=0;u<2;u++) for(unsigned l=0;l<32;l++)
            if(!singular((h<<16)|(u<<13)|lane(l))) neg[u]|=1u<<l;
        double t=now();
        prep+=t-start;
        fold(M,p,neg);
        for(unsigned u=0;u<2;u++) transform(work[u],n);
        double z=now();
        wht+=z-t;
        for(unsigned u=0;u<2;u++)
            if(!collect(n,(h<<16)|(u<<13),M,p,neg[u],work[u],topmin)) return 0;
        *sc+=now()-z;
    }
    *gen=prep+wht;
    if(getenv("FPV")) fprintf(stderr,"prep %.4f transform %.4f\n",prep,wht);
    long f1=0,f2=0,f3=0;
    for(int k=1;k<=23;k++){
        f1+=k*freq[k]; f2+=k*(k-1)/2*freq[k]; f3+=k*(k-1)*(k-2)/6*freq[k];
        if(k>=2) tv[k*(k-1)/2]=freq[k];
    }
    return freq[32]==1 && freq[40]==LINES && f1==2422418400L && f2==1485507600L && f3==648842400L;
}
