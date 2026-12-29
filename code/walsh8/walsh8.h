/* Direct spectrum of the minimum shell. Coordinates as in #46 and #77. */
#define B 4096u
#define ROWS (4*B)
#define BLOCK_ROWS 512u
#define BLOCKS (B/BLOCK_ROWS)
typedef __m512i vec;
static vec packed[256], signs[128], tile[8*BLOCK_ROWS];
static vec folded[2][4][B/2], work[2][B];
static word line[LINES], extra[LINES];
static uint8_t countrow[ROWS];
static uint16_t dest[ROWS];
static unsigned begin[BLOCKS][17], lineoff[BLOCKS];
static _Alignas(64) uint8_t index8[LINES+64];
#ifdef __AVX512BITALG__
static _Alignas(64) uint8_t low[LINES+64], base[LINES+64];
#endif
static int nextra, byteok;
#ifndef BYTE_LIMIT
#define BYTE_LIMIT 63
#endif
#if BYTE_LIMIT < 0 || BYTE_LIMIT > 63
#error "BYTE_LIMIT must be in 0..63"
#endif
static long freq[256];
static double scatter_time;
#ifdef WALSH_PROFILE
static double tail_time;
static unsigned groups,replays;
#endif
static word lane(unsigned l){ return ((l&3)<<14)|((l>>2)<<28); }
static int singular(word y){ return !parity(((y>>16)&y)^(linear&y)); }
static unsigned insert_zero(unsigned i,unsigned p){ return i+(i&-p); }
static unsigned remove_bit(unsigned x,unsigned p){ return (x&(p-1))|((x>>1)&-p); }
static unsigned lane_index(word f){ return ((f>>14)&3)|((f>>26)&60); }

static int setup(void){
    for(unsigned j=0;j<128;j++){
        _Alignas(64) int8_t v[64];
        for(unsigned l=0;l<64;l++) v[l]=(parity(j&l)^(j>>6))?-1:1;
        signs[j]=_mm512_load_si512(v);
    }
    /* One byte counts negative terms in two adjacent prefixes. Bit 7
       indicates whether toggling bit 0 of h negates this line. */
    for(unsigned j=0;j<256;j++){
        vec x=signs[j&127],y=signs[(j&127)^((j&128)>>1)];
        packed[j]=_mm512_or_si512(_mm512_and_si512(_mm512_srli_epi16(x,1),_mm512_set1_epi8(1)),
                                   _mm512_and_si512(y,_mm512_set1_epi8(16)));
    }
    unsigned start[ROWS],used[B]={0},max=0;
    uint8_t keep[LINES];
    for(int i=0;i<LINES;i++){
        unsigned x=beta[i]%B,r=beta[i]%ROWS;
        if(++used[x]>max) max=used[x];
        keep[i]=used[x]<=BYTE_LIMIT && countrow[r]<15;
        if(keep[i]) countrow[r]++;
        else extra[nextra++]=beta[i];
    }
    /* Counting sort within each block of four planes. Store local
       destinations for the tile, global offsets for the line stream. */
    unsigned total=0;
    for(unsigned q=0;q<BLOCKS;q++){
        unsigned *pos=begin[q];
        pos[0]=q*4*BLOCK_ROWS;
        for(unsigned j=0;j<4;j++) for(unsigned k=0;k<BLOCK_ROWS;k++){
            unsigned r=j*B+q*BLOCK_ROWS+k;
            pos[countrow[r]+1]++;
        }
        for(unsigned d=1;d<=16;d++) pos[d]+=pos[d-1];
        unsigned next[16];
        memcpy(next,pos,sizeof(next));
        for(unsigned j=0;j<4;j++) for(unsigned k=0;k<BLOCK_ROWS;k++){
            unsigned r=j*B+q*BLOCK_ROWS+k;
            dest[next[countrow[r]]++]=r;
        }
        lineoff[q]=total;
        for(unsigned i=pos[0];i<pos[16];i++){
            unsigned r=dest[i];
            start[r]=total;
            total+=countrow[r];
            dest[i]=r%BLOCK_ROWS+(r/B)*BLOCK_ROWS;
        }
    }
    for(int i=0;i<LINES;i++) if(keep[i]){
        word f=beta[i];
        line[start[f%ROWS]++]=lane_index(f)|(((f>>16)&(B-1))<<6);
    }
    if(getenv("FPV")) fprintf(stderr,"maxrow %u extra %d\n",max,nextra);
    /* Two groups of <=63 terms fit in a signed byte. If this bound
       holds even before partitioning, repair the excess in place. */
#ifdef WALSH_PROFILE
    if(getenv("FPV")){
        unsigned size[ROWS]={0},small=0;
        for(unsigned i=0;i<LINES;i++) size[beta[i]%ROWS]++;
        for(unsigned i=0;i<ROWS;i++) if(size[i]<=5) small+=size[i];
        fprintf(stderr,"short5 %u\n",small);
    }
#endif
    byteok=max<=63;
    return !getenv("WALSH_WIDE");
}

/* Six lane bits select a row of the 64-point Hadamard matrix. Bit
   six gives the sign at even h, bit seven its change at h+1. */
static void build(unsigned h){
#ifdef __AVX512BITALG__
    /* Refresh the four high bits of h once per 256 prefixes. */
    if(!(h&255)){
        for(int i=0;i<LINES;i++){
            low[i]=(uint8_t)(line[i]>>6);
            base[i]=(line[i]&63)|((line[i]&64)<<1)|(parity((line[i]>>6)&h)<<6);
        }
    }
    for(int i=0;i<LINES;i+=64){
        vec z=_mm512_load_si512(low+i);
        vec t=_mm512_popcnt_epi8(_mm512_and_si512(z,_mm512_set1_epi8(h)));
        vec v=_mm512_xor_si512(_mm512_load_si512(base+i),_mm512_slli_epi16(_mm512_and_si512(t,_mm512_set1_epi8(1)),6));
        _mm512_store_si512(index8+i,v);
    }
#else
    for(int i=0;i<LINES;i+=16){
        vec z=_mm512_loadu_si512(line+i);
        vec t=_mm512_popcnt_epi32(_mm512_and_si512(z,_mm512_set1_epi32(h<<6)));
        vec sign=_mm512_slli_epi32(_mm512_and_si512(t,_mm512_set1_epi32(1)),6);
        vec flipbit=_mm512_slli_epi32(_mm512_and_si512(z,_mm512_set1_epi32(64)),1);
        vec v=_mm512_or_si512(_mm512_and_si512(z,_mm512_set1_epi32(63)),sign);
        _mm_storeu_si128((__m128i*)(index8+i),_mm512_cvtepi32_epi8(_mm512_or_si512(v,flipbit)));
    }
#endif
}
/* Each block is needed only once per pair of prefixes. The two blocks
   related by XOR M can be consumed together before reusing this tile. */
static void fill_block(unsigned q,vec *out){
    double t=now();
    unsigned at=lineoff[q];
    const unsigned *pos=begin[q];
#define GROUP(d) do{ \
    for(unsigned i=pos[d];i<pos[d+1];i++){ \
        vec v=_mm512_setzero_si512(); \
        for(int j=0;j<d;j++) v=_mm512_add_epi8(v,packed[index8[at++]]); \
        out[dest[i]]=v; \
    } \
}while(0)
    GROUP(0); GROUP(1); GROUP(2); GROUP(3); GROUP(4); GROUP(5);
    GROUP(6); GROUP(7); GROUP(8); GROUP(9); GROUP(10); GROUP(11);
    GROUP(12); GROUP(13); GROUP(14); GROUP(15);
#undef GROUP
    scatter_time+=now()-t;
}

#define P8(x,y) do{vec t=_mm512_sub_epi8(x,y); x=_mm512_add_epi8(x,y); y=t;}while(0)
/* The two nibbles are counts m <= 15. Reconstruct d-2m before
   transforming the four planes. Mask off bits from adjacent bytes. */
static inline __attribute__((always_inline)) void first4(const vec *src,unsigned x,vec *a,vec *b){
    for(unsigned j=0;j<4;j++){
        vec v=src[x%BLOCK_ROWS+j*BLOCK_ROWS];
        vec d=_mm512_set1_epi8(countrow[x+j*B]);
        vec lo=_mm512_and_si512(_mm512_slli_epi16(v,1),_mm512_set1_epi8(30));
        vec hi=_mm512_and_si512(_mm512_srli_epi16(v,3),_mm512_set1_epi8(30));
        a[j]=_mm512_sub_epi8(d,lo);
        b[j]=_mm512_sub_epi8(d,hi);
    }
    P8(a[0],a[1]); P8(a[2],a[3]); P8(a[0],a[2]); P8(a[1],a[3]);
    P8(b[0],b[1]); P8(b[2],b[3]); P8(b[0],b[2]); P8(b[1],b[3]);
}
static inline vec combine(vec a,vec b,uint64_t m){
    return _mm512_add_epi8(a,_mm512_mask_sub_epi8(b,m,_mm512_setzero_si512(),b));
}

/* h is even. Its partner has mask M^1 and the same pivot p>=2.
   Representatives x,x+1 use partners y,y^1 in opposite orders. */
static void fold_pair(unsigned M,unsigned p,const uint64_t *neg){
    uint64_t odd[4];
    for(int j=0;j<4;j++) odd[j]=neg[j]^-(uint64_t)((linear>>16)&1);
    unsigned pivot=p/BLOCK_ROWS;
    for(unsigned q=0;q<BLOCKS;q++){
        if(q&pivot) continue;
        fill_block(q,tile);
        const vec *other=tile;
        if(pivot){
            fill_block(q^(M/BLOCK_ROWS),tile+4*BLOCK_ROWS);
            other=tile+4*BLOCK_ROWS;
        }
        unsigned n=pivot?BLOCK_ROWS:BLOCK_ROWS/2;
        unsigned start=pivot?remove_bit(q,pivot)*BLOCK_ROWS:q*n;
        for(unsigned i=start;i<start+n;i+=2){
            unsigned x=insert_zero(i,p),y=x^M;
            vec a0[4],a1[4],b0[4],b1[4],c0[4],c1[4],d0[4],d1[4];
            first4(tile,x,a0,a1);
            first4(other,y,b0,b1);
            for(int j=0;j<4;j++) folded[0][j][i]=combine(a0[j],b0[j],neg[j]);
            first4(tile,x+1,c0,c1);
            for(int j=0;j<4;j++) folded[1][j][i+1]=combine(c1[j],b1[j],odd[j]);
            first4(other,y^1,d0,d1);
            for(int j=0;j<4;j++){
                folded[0][j][i+1]=combine(c0[j],d0[j],neg[j]);
                folded[1][j][i]=combine(a1[j],d1[j],odd[j]);
            }
        }
    }
}
#define ADD _mm512_add_epi16
#define SUB _mm512_sub_epi16
/* Individual terms for excess rows, exceptional prefixes and the wide check. */
__attribute__((noinline,cold)) static void contribute(word prefix,unsigned M,unsigned p,uint64_t neg,const word *terms,int count,vec *bytes){
    for(int i=0;i<count;i++){
        word f=terms[i],x=f&(B-1),l=lane_index(f);
        vec v=signs[l|(parity(f&prefix)<<6)];
        if(x&p){
            x^=M;
            v=_mm512_mask_sub_epi8(v,neg,_mm512_setzero_si512(),v);
        }
        unsigned j=remove_bit(x,p);
        if(bytes){
            bytes[j]=_mm512_add_epi8(bytes[j],v);
            continue;
        }
        work[0][j]=ADD(work[0][j],_mm512_cvtepi8_epi16(_mm512_castsi512_si256(v)));
        work[1][j]=ADD(work[1][j],_mm512_cvtepi8_epi16(_mm512_extracti64x4_epi64(v,1)));
    }
}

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
static inline __attribute__((always_inline)) void radix16(vec *a,unsigned d){
    radix8(a,d);radix8(a+8*d,d);
    for(int j=0;j<8;j++) PAIR(a[j*d],a[(j+8)*d]);
}
/* Each row of the Walsh matrix starts with +1, so adding 288 at
   input zero shifts every output by 288, also modulo 2^16. Use a
   local 16-vector block to avoid materializing the expanded input. */
static inline __attribute__((always_inline)) void blocks256(vec *a,vec *src,int high,unsigned n){
    for(unsigned block=0;block<n;block+=256){
        for(unsigned i=block;i<block+256;i+=16){
            if(src){
                vec tmp[16];
                for(int j=0;j<16;j++){
                    const __m256i *z=(const __m256i *)(src+i+j);
                    tmp[j]=_mm512_cvtepi8_epi16(_mm256_load_si256(z+high));
                }
                if(!i) tmp[0]=ADD(tmp[0],_mm512_set1_epi16(288));
                radix16(tmp,1);
                for(int j=0;j<16;j++) a[i+j]=tmp[j];
            }else{
                if(!i) a[0]=ADD(a[0],_mm512_set1_epi16(288));
                radix16(a+i,1);
            }
        }
        for(unsigned i=block;i<block+16;i++) radix16(a+i,16);
    }
}
static inline __attribute__((always_inline)) void transform(vec *a,vec *src,int high,unsigned n){
    blocks256(a,src,high,n);
#ifdef WALSH_PROFILE
    double t=now();
#endif
    if(n==B){
        for(unsigned j=0;j<256;j++) radix16(a+j,256);
    }else{
        for(unsigned j=0;j<256;j++) radix8(a+j,256);
    }
#ifdef WALSH_PROFILE
    tail_time+=now()-t;
#endif
}
static __attribute__((noinline,cold)) int exceptions(vec v,word prefix,unsigned p,unsigned i,
                                                    int half,int topmin){
    uint64_t big=_mm512_cmpge_epu8_mask(v,_mm512_set1_epi8(8));
    _Alignas(64) uint8_t vals[64];
    _mm512_store_si512(vals,v);
    while(big){
        unsigned l=__builtin_ctzll(big),k=vals[l];
        freq[k]++;
        if(k<128 && (k&7)) freq[k&7]--;  /* undo alias, bin zero unused */
        if(k>=24 || (int)(k*(k-1)/2)>=topmin){
            /* In collect the byte parity selects the lane half.
               In finish it selects the adjacent row 256 words away. */
            unsigned h=half<0 ? (l&1) : (unsigned)half;
            unsigned row=half<0 ? i : i+((l&1)<<8);
            word id=prefix|lane((l>>1)|(h<<5))|insert_zero(row,p);
            if(!singular(id)) id|=p;
            if(k<=23) record(id,S-1,k*(k-1)/2);
            else if(k!=40 && (k!=32 || id)) return 0;
        }
        big&=big-1;
    }
    return 1;
}
static inline __attribute__((always_inline)) void flush_bins(vec *tally,vec *sum){
    for(int j=0;j<4;j++){
        vec lo=_mm512_and_si512(tally[j],_mm512_set1_epi8(15));
        vec hi=_mm512_sub_epi8(tally[j],lo);
        sum[2*j]=_mm512_add_epi64(sum[2*j],_mm512_sad_epu8(lo,_mm512_setzero_si512()));
        sum[2*j+1]=_mm512_add_epi64(sum[2*j+1],_mm512_sad_epu8(hi,_mm512_setzero_si512()));
        tally[j]=_mm512_setzero_si512();
    }
}
static inline __attribute__((always_inline)) int collect(unsigned n,word prefix,unsigned p,uint64_t neg,vec a[2][B],int topmin){
    vec tally[4]={0},sum[8]={0},lookup[4],bad=_mm512_setzero_si512();
    /* One byte tracks a pair of bins (2j,2j+1). The low nibble counts
       even, the high nibble odd. Flush at 15 to avoid either carry.
       PSHUFB uses the low nibble, with bit 7 forcing zero. Repeating
       the table at offset 8 aliases both halves; correct below. */
    for(int j=0;j<4;j++) lookup[j]=_mm512_set1_epi64(0x1001LL<<(j*16));
    for(unsigned i=0;i<n;i++){
        vec x=a[0][i];
        vec y=a[1][i];
        if(!p){
            x=_mm512_maskz_mov_epi16((unsigned)~neg,x);
            y=_mm512_maskz_mov_epi16((unsigned)~(neg>>32),y);
        }
        bad=_mm512_or_si512(bad,_mm512_or_si512(x,y));
        /* W+288 is a multiple of 256 on the valid lanes. Check that
           invariant separately and interleave the two high bytes. */
        vec v=_mm512_or_si512(_mm512_srli_epi16(x,8),y);
        for(int j=0;j<4;j++) tally[j]=_mm512_add_epi8(tally[j],_mm512_shuffle_epi8(lookup[j],v));
        if(_mm512_cmpge_epu8_mask(v,_mm512_set1_epi8(8)) &&
           !exceptions(v,prefix,p,i,-1,topmin)) return 0;
        if(i%15==14 || i+1==n) flush_bins(tally,sum);
    }
    for(int j=1;j<=7;j++) freq[j]+=_mm512_reduce_add_epi64(sum[j])>>(4*(j&1));
    return !_mm512_test_epi16_mask(bad,_mm512_set1_epi16(255));
}
/* For p>1 all 32 lanes are valid. Pack the high bytes of rows
   i + 512*k and i + 512*k + 256, keeping the same lane half.
   A nonzero low byte invalidates the whole scan, as in collect. */
static inline __attribute__((always_inline)) void last8(const vec *a, vec *v, vec *bad){
    vec x[8];
    for(int k=0;k<8;k++) x[k]=a[256*k];
    radix8(x,1);
    for(int k=0;k<4;k++){
        *bad=_mm512_or_si512(*bad,_mm512_or_si512(x[k*2],x[k*2+1]));
        v[k]=_mm512_or_si512(_mm512_srli_epi16(x[k*2],8),x[k*2+1]);
    }
}
static __attribute__((noinline)) int finish(const vec *a,word prefix,unsigned p,unsigned high,int topmin){
    unsigned pending[256],num=0;
    vec tally[4]={0},sum[8]={0},lookup[4],bad=_mm512_setzero_si512();
    for(int j=0;j<4;j++) lookup[j]=_mm512_set1_epi64(0x1001LL<<(j*16));
    for(unsigned i=0;i<256;i++){
        vec v[4];
        last8(a+i,v,&bad);
        vec any=_mm512_or_si512(_mm512_or_si512(v[0],v[1]),_mm512_or_si512(v[2],v[3]));
        if(_mm512_cmpge_epu8_mask(any,_mm512_set1_epi8(8))) pending[num++]=i;
        for(int j=0;j<4;j++){
            vec x=_mm512_add_epi8(_mm512_shuffle_epi8(lookup[j],v[0]),_mm512_shuffle_epi8(lookup[j],v[1]));
            vec y=_mm512_add_epi8(_mm512_shuffle_epi8(lookup[j],v[2]),_mm512_shuffle_epi8(lookup[j],v[3]));
            tally[j]=_mm512_add_epi8(tally[j],_mm512_add_epi8(x,y));
        }
        /* Four votes per iteration, 3*4 < 16 for either nibble. */
        if(i%3==2 || i==255) flush_bins(tally,sum);
    }
    if(_mm512_test_epi16_mask(bad,_mm512_set1_epi16(255))) return 0;
    for(int j=1;j<=7;j++) freq[j]+=_mm512_reduce_add_epi64(sum[j])>>(4*(j&1));
    /* Replay only groups with a byte >= 8. Keep the rare scalar
       recording path and its register saves out of the main loop. */
#ifdef WALSH_PROFILE
    groups+=256;
    replays+=num;
#endif
    for(unsigned j=0;j<num;j++){
        unsigned i=pending[j];
        vec v[4];
        last8(a+i,v,&bad);
        for(unsigned k=0;k<4;k++) if(!exceptions(v[k],prefix,p,i+k*512,high,topmin)) return 0;
    }
    return 1;
}

__attribute__((noinline)) static int reduced(int topmin,double *gen,double *sc){
    int narrow=setup();
    if(getenv("FPV")) fprintf(stderr,"narrow %d\n",narrow);
    double prep=0,wht=0,ft=0;
    for(unsigned h=0;h<B;h++){
        double start=now();
        unsigned M=(h^linear)&(B-1),p=M?1u<<(31-__builtin_clz(M)):0,n=M?B/2:B;
        uint64_t neg[4]={0};
        for(unsigned u=0;u<4;u++) for(unsigned l=0;l<64;l++)
            if(!singular((h<<16)|(u<<12)|lane(l))) neg[u]|=UINT64_C(1)<<l;
        /* Keep both M=0 and M=1 on the independent wide path. */
        int fast=narrow && p>1;
        /* Refresh cached high bits even if the first pair uses the wide path. */
        if(narrow && !(h&1)) build(h);
        double t=now();
        prep+=t-start;
        if(fast && !(h&1)) fold_pair(M,p,neg);
        double z=now();
        ft+=z-t;
        for(unsigned u=0;u<4;u++){
            double st=now();
            vec *src=folded[h&1][u];
            word prefix=(h<<16)|(u<<12);
            if(!fast){
                for(int j=0;j<2;j++) memset(work[j],0,n*sizeof(vec));
                contribute(prefix,M,p,neg[u],beta,LINES,NULL);
                src=NULL;
            }else if(nextra && byteok){
                contribute(prefix,M,p,neg[u],extra,nextra,src);
            }else if(nextra){
                for(unsigned i=0;i<n;i++){
                    work[0][i]=_mm512_cvtepi8_epi16(_mm512_castsi512_si256(src[i]));
                    work[1][i]=_mm512_cvtepi8_epi16(_mm512_extracti64x4_epi64(src[i],1));
                }
                contribute(prefix,M,p,neg[u],extra,nextra,NULL);
                src=NULL;
            }
#ifdef WALSH_VERIFY
            if(fast){
                static vec expected[2][B];
                for(unsigned i=0;i<n;i++){
                    expected[0][i]=src?_mm512_cvtepi8_epi16(_mm512_castsi512_si256(src[i])):work[0][i];
                    expected[1][i]=src?_mm512_cvtepi8_epi16(_mm512_extracti64x4_epi64(src[i],1)):work[1][i];
                }
                for(int j=0;j<2;j++) memset(work[j],0,n*sizeof(vec));
                contribute(prefix,M,p,neg[u],beta,LINES,NULL);
                for(int j=0;j<2;j++) if(memcmp(work[j],expected[j],n*sizeof(vec))) return 0;
            }
#endif
            if(src){
                for(int j=0;j<2;j++){
                    /* Reuse one 128 KiB half. scan includes the last radix. */
                    blocks256(work[0],src,j,B/2);
                    double stop=now();
                    wht+=stop-st;
                    if(!finish(work[0],prefix,p,j,topmin)) return 0;
                    st=now();
                    *sc+=st-stop;
                }
            }else{
                for(int j=0;j<2;j++) transform(work[j],NULL,j,n);
                double stop=now();
                wht+=stop-st;
                if(!collect(n,prefix,p,neg[u],work,topmin)) return 0;
                *sc+=now()-stop;
            }
        }
    }
    prep+=scatter_time;
    ft-=scatter_time;
    if(getenv("FPV")) fprintf(stderr,"fold %.4f\n",ft);
    wht+=ft;
    *gen=prep+wht;
    if(getenv("FPV")) fprintf(stderr,"prep %.4f transform %.4f\n",prep,wht);
#ifdef WALSH_PROFILE
    if(getenv("FPV")) fprintf(stderr,"groups %u replays %u\n",groups,replays);
    if(getenv("FPV")) fprintf(stderr,"scatter %.5f tail %.5f\n",scatter_time,tail_time);
#endif
    long f1=0,f2=0,f3=0;
    for(int k=1;k<=23;k++){
        f1+=k*freq[k]; f2+=k*(k-1)/2*freq[k]; f3+=k*(k-1)*(k-2)/6*freq[k];
        if(k>=2) tv[k*(k-1)/2]=freq[k];
    }
    return freq[32]==1 && freq[40]==LINES && f1==2422418400L && f2==1485507600L && f3==648842400L;
}
