/* Bits 0..10 represent (E_i-E_11)/2, bit 11 is d=E_11 mod 2. */
static int read_basis(void){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++){
        unsigned a;
        if(scanf("%u",&a)!=1 || a>1) return 0;
        basis[i]|=a<<j;
    }
    return 1;
}

static int project(void){
    linear=0;
    for(int i=0;i<N;i++){
        unsigned norm=0;
        dual[i]=0;
        for(int j=0;j<N;j++){
            unsigned v=0;
            for(word x=basis[i];x;x&=x-1) v+=(unsigned)G[j][__builtin_ctz(x)];
            dual[i]|=(v&1)<<j;
            if((basis[i]>>j)&1) norm+=v;
        }
        linear|=((norm>>1)&1u)<<i;
    }
    for(int i=0;i<N;i++) for(int j=0;j<N;j++)
        if(parity(dual[i]&basis[j])!=((i^j)==16)) return 0;
    if((inner && (linear&4095)) || (linear&2048)) return 0;
    for(int j=0;j<LINES;j++){
        word x=0,z=0;
        for(int i=0;i<N;i++) x|=(word)(X[j*N+i]&1)<<i;
        for(int i=0;i<N;i++) z|=(word)parity(x&dual[i])<<i;
        beta[j]=z;
    }
    return 1;
}

/* Outside d-perp there is no cancellation assumption. Spread the
   characters by a symmetric shear that fixes the frame class. */
static void shear_outer(void){
    for(unsigned i=0;i<16;i++) if(i!=11)
        for(unsigned j=0;j<16;j++) if(j!=11)
            if((0x9e3779b9u*(1u+17u*(i+j)+i*j))&0x40000000u) basis[i]^=basis[16+j];
}

static unsigned off[8193], code[LINES];
static vec axes[2][8][1033];
#ifdef CHECK_AXES
static vec before[2][8][1024];
#endif

static void index_even(void){
    unsigned pos[8192];
    for(int i=0;i<LINES;i++) if(!(beta[i]&2048))
        off[1+4*(beta[i]&2047)+((beta[i]>>12)&3)]++;
    for(int i=0;i<8192;i++) off[i+1]+=off[i];
    memcpy(pos,off,sizeof(pos));
    for(int i=0;i<LINES;i++){
        word f=beta[i];
        if(f&2048) continue;
        unsigned j=4*(f&2047)+((f>>12)&3);
        code[pos[j]++]=((f>>16&2047)<<6)|lane_index(f);
    }
}

static inline void even_row(unsigned x,unsigned h,vec *v){
    unsigned at=off[4*x];
    for(unsigned j=0;j<4;j++){
        unsigned end=off[4*x+j+1];
        vec lo=_mm512_setzero_si512(),hi=lo;
        while(at<end){
            unsigned stop=at+127<end?at+127:end;
            vec t=_mm512_setzero_si512();
            for(;at<stop;at++){
                unsigned c=code[at];
                t=_mm512_add_epi8(t,signs[(c&63)|(parity((c>>6)&h)<<6)]);
            }
            lo=ADD(lo,_mm512_cvtepi8_epi16(_mm512_castsi512_si256(t)));
            hi=ADD(hi,_mm512_cvtepi8_epi16(_mm512_extracti64x4_epi64(t,1)));
        }
        v[2*j]=lo;
        v[2*j+1]=hi;
    }
    for(int j=0;j<2;j++){
        PAIR(v[j],v[j+2]); PAIR(v[j+4],v[j+6]);
        PAIR(v[j],v[j+4]); PAIR(v[j+2],v[j+6]);
    }
}

/* Walsh transforms on the two coordinate subspaces. Include the
   constant character and the +288 bias on the first side only. */
static void make_axes(unsigned h,unsigned p,unsigned mask,const uint64_t *neg){
    for(unsigned side=0;side<2;side++){
        unsigned m=side?1023^mask:mask;
        unsigned n=1u<<__builtin_popcount(m);
        for(unsigned i=0;i<n;i++){
            if(side && !i){
                for(unsigned j=0;j<8;j++) axes[side][j][0]=_mm512_setzero_si512();
                continue;
            }
            unsigned x=insert_zero(_pdep_u32(i,m),p);
            vec a[8],b[8];
            even_row(x,h,a);
            even_row(x^h,h,b);
            for(unsigned j=0;j<8;j++){
                unsigned flip=neg[j/2]>>(32*(j&1));
                vec z=ADD(a[j],_mm512_mask_sub_epi16(b[j],flip,_mm512_setzero_si512(),b[j]));
                axes[side][j][i]=i?z:ADD(z,_mm512_set1_epi16(288));
            }
        }
#ifdef CHECK_AXES
        /* Save the untransformed coefficients for comparison. */
        for(unsigned j=0;j<8;j++)
            for(unsigned i=m;;i=(i-1)&m){
                before[side][j][i]=axes[side][j][_pext_u32(i,m)];
                if(!i) break;
            }
#endif
        for(unsigned j=0;j<8;j++){
            vec *v=axes[side][j];
            unsigned d=1;
            if(n>=16){
                for(unsigned i=0;i<n;i+=16) radix16(v+i,1);
                d=16;
            }
            for(;d*8<=n;d*=8)
                for(unsigned i=0;i<n;i+=8*d)
                    for(unsigned u=0;u<d;u++) radix8(v+i+u,d);
            for(;d<n;d*=2)
                for(unsigned i=0;i<n;i+=2*d)
                    for(unsigned u=0;u<d;u++) PAIR(v[i+u],v[i+d+u]);
        }
    }
}

static inline __attribute__((always_inline)) void last_split(const vec *a,vec *v,vec *bad,
                                                             unsigned mask,unsigned i,unsigned j){
    vec x[4],out[4];
    for(unsigned k=0;k<4;k++) x[k]=a[256*k];
    PAIR(x[0],x[1]); PAIR(x[2],x[3]); PAIR(x[0],x[2]); PAIR(x[1],x[3]);
    for(unsigned k=0;k<4;k++){
        unsigned r=i+256*k;
        vec mid=ADD(axes[0][j][_pext_u32(r,mask)],axes[1][j][_pext_u32(r,~mask)]);
        out[k]=ADD(mid,x[k]);
        x[k]=SUB(mid,x[k]);
        *bad=_mm512_or_si512(*bad,_mm512_or_si512(out[k],x[k]));
    }
    for(int k=0;k<2;k++){
        v[k]=_mm512_or_si512(_mm512_srli_epi16(out[2*k],8),out[2*k+1]);
        v[k+2]=_mm512_or_si512(_mm512_srli_epi16(x[2*k],8),x[2*k+1]);
    }
}

#ifdef CHECK_AXES
static int check_axes(word prefix,unsigned p,unsigned mask,uint64_t neg,vec *src){
    for(int j=0;j<2;j++) memset(work[j],0,2048*sizeof(vec));
    contribute(prefix,prefix>>16,p,neg,beta,LINES,NULL);
    for(unsigned half=0;half<2;half++) for(unsigned i=0;i<1024;i++){
        unsigned j=((prefix>>12)&3)*2+half;
        vec a=_mm512_setzero_si512();
        if(!(i&~mask)) a=before[0][j][i];
        else if(!(i&mask)) a=before[1][j][i];
        if(!i) a=SUB(a,_mm512_set1_epi16(288));
        const __m256i *b=(const __m256i *)(src+1024+i);
        if(_mm512_cmpneq_epi16_mask(a,work[half][i]) ||
           _mm512_cmpneq_epi16_mask(_mm512_cvtepi8_epi16(_mm256_load_si256(b+half)),work[half][i+1024])){
            fprintf(stderr,"coefficient mismatch %u %u %u\n",prefix,half,i);
            return 0;
        }
    }
    return 1;
}
#endif
