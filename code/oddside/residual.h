/* Whenever translation by d changes q, the singular point has K=1+P/128+8*delta.
   Each lane is a separate Walsh transform of length 2048. */
#define WIDTH 2048u
static unsigned offsets[WIDTH+1];
static word even_terms[LINES];
static long repaired, collisions, hidden, six_count;

static void index_by_row(void){
    unsigned pos[WIDTH];
#ifdef ALL_PIVOTS
    memset(offsets,0,sizeof offsets);
#endif
    for(unsigned i=0;i<LINES;i++) if(!(beta[i]&WIDTH))
        offsets[(beta[i]&(WIDTH-1))+1]++;
    for(unsigned i=0;i<WIDTH;i++) offsets[i+1]+=offsets[i];
    memcpy(pos,offsets,sizeof(pos));
    for(unsigned i=0;i<LINES;i++) if(!(beta[i]&WIDTH))
        even_terms[pos[beta[i]&(WIDTH-1)]++]=beta[i];
}

static int coefficient(unsigned row,word fixed){
    int a=0;
    for(unsigned i=offsets[row];i<offsets[row+1];i++)
        a+=1-2*parity(even_terms[i]&fixed);
    return a;
}

/* Column zero gives the exact number of corrections, since 2048
   is both the width and the separation between the q=1 values. */
static vec totals(word prefix,const vec *src,unsigned high){
    vec a=_mm512_set1_epi16(32);
    for(unsigned i=0;i<offsets[1];i++){
        word f=even_terms[i];
        vec v=signs[lane_index(f)|(parity(f&prefix)<<6)];
        a=ADD(a,_mm512_cvtepi8_epi16(high?_mm512_extracti64x4_epi64(v,1):_mm512_castsi512_si256(v)));
    }
    const __m256i *p=(const __m256i *)src;
    return SUB(a,_mm512_cvtepi8_epi16(_mm256_load_si256(p+high)));
}

static void scalar_walsh(int *v){
    for(unsigned d=1;d<WIDTH;d*=2)
        for(unsigned i=0;i<WIDTH;i+=2*d)
            for(unsigned j=i;j<i+d;j++){
                int a=v[j], b=v[j+d];
                v[j]=a+b;
                v[j+d]=a-b;
            }
}

static int record_large(unsigned k,word fixed,unsigned i,int topmin){
    if(k<8) return 1;
#ifdef ALL_PIVOTS
    if(k>23 && k!=40 && !(k==32 && !(fixed|i))) return 0;
#else
    /* A fixed frame never places the origin in the outer half. */
    if(k>23 && k!=40) return 0;
#endif
    freq[k]++;
    if(k&7) freq[k&7]--;
    if(k<=23 && (int)(k*(k-1)/2)>=topmin){
        word id=fixed|i;
        if(!singular(id)) id|=WIDTH;
        record(id,S-1,k*(k-1)/2);
    }
    return 1;
}

/* Masks for each packed pair of rows, indexed by i + 256*j.
   A missing position is known to have K >= 8. Its low three bits
   were already tallied. Update only the large-bin pass. */
static uint64_t certain[1024], skip[1024];
static long dense;
static int correct(const vec *a,word fixed,unsigned l,unsigned r,int topmin){
    unsigned i=r&255, j=r>>9, b=2*(l&31)+((r>>8)&1);
    vec v[4],bad=_mm512_setzero_si512();
    last8(a+i,v,&bad);
    unsigned char data[64];
    _mm512_storeu_si512(data,v[j]);
    if(data[b]<8) return 0;
    skip[i+256*j]|=UINT64_C(1)<<b;
    return record_large(data[b],fixed,r,topmin);
}

/* Walsh coefficient of the unknown support after subtracting the
   already located (negative provisional value) corrections. */
static int moment(unsigned r,word fixed,const int8_t *col,const unsigned *known,unsigned n){
    int v=coefficient(r,fixed)-col[64*r];
    for(unsigned i=0;i<n;i++) v-=1-2*parity(known[i]&r);
    return v;
}

static __attribute__((noinline)) int repair(const vec *a,const vec *src,word prefix,unsigned l,int missing,int topmin){
    if(missing<1) return 0;
    repaired++;
    hidden+=missing;
    word fixed=prefix|lane(l);
    const int8_t *col=(const int8_t *)src+l;
    if(missing<=2){
        unsigned known[WIDTH],n=0;
        for(unsigned j=0;j<4;j++) for(unsigned i=0;i<256;i++){
            unsigned t=(certain[i+256*j]>>(2*(l&31)))&3;
            if(t&1) known[n++]=i+512*j;
            if(t&2) known[n++]=i+512*j+256;
        }
        unsigned at=0, differing=0;
        for(unsigned r=1;r<WIDTH;r*=2){
            int x=moment(r,fixed,col,known,n);
            if(x==-missing) at|=r;
            else if(!x && missing==2) differing|=r;
            else if(x!=missing) return 0;
        }
        if(missing==2){
            if(!differing) return 0;
            collisions++;
            /* Label the two points by one distinguishing coordinate. */
            unsigned p=differing&-differing;
            for(unsigned m=differing^p;m;m&=m-1){
                unsigned r=m&-m;
                int x=moment(r|p,fixed,col,known,n);
                if(x==-2) at|=r;
                else if(x!=2) return 0;
            }
            if(!correct(a,fixed,l,at^differing,topmin)) return 0;
        }
        return correct(a,fixed,l,at,topmin);
    }
    /* Use exact scalar transforms for the remaining collision cases. */
    dense++;
    int v[WIDTH],w[WIDTH];
    for(unsigned i=0;i<WIDTH;i++){
        v[i]=col[64*i];
        w[i]=coefficient(i,fixed);
    }
    scalar_walsh(v);
    scalar_walsh(w);
    int found=0;
    for(unsigned i=0;i<WIDTH;i++){
        int diff=w[i]-v[i]+32;
        if(diff==2048){
            if(v[i]>=-128){
                found++;
                if(!correct(a,fixed,l,i,topmin)) return 0;
            }
        }else if(diff) return 0;
    }
    return found==missing;
}

/* Each odd term formerly had a zero even partner. Move x to x XOR M
   and apply the sign determined by the singular lift of the lane. */
static void odd_pair(unsigned M,const uint64_t *neg){
    for(unsigned q=4;q<8;q++){
        fill_block(q,tile);
        for(unsigned i=0;i<BLOCK_ROWS;i++){
            unsigned x=(q*BLOCK_ROWS+i)^(M&(BLOCK_ROWS-1));
            vec a[4],b[4];
            first4(tile,x,a,b);
            for(unsigned u=0;u<4;u++){
                uint64_t other=neg[u]^-(uint64_t)((linear>>16)&1);
                folded[0][u][x^M]=_mm512_mask_sub_epi8(a[u],neg[u],_mm512_setzero_si512(),a[u]);
                folded[1][u][x^M^1]=_mm512_mask_sub_epi8(b[u],other,_mm512_setzero_si512(),b[u]);
            }
        }
    }
}

#ifdef ODD_VERIFY
/* Reference includes all even and odd characters, directly folded
   by the original wide implementation. Check every outer point. */
static vec reference[2][WIDTH];
static int check_points(const vec *a,unsigned high,unsigned redo){
    vec bad=_mm512_setzero_si512();
    for(unsigned i=0;i<256;i++){
        vec v[4];
        last8(a+i,v,&bad);
        for(unsigned j=0;j<4;j++){
            unsigned t=i+256*j;
            uint64_t plus=certain[t]|(redo?skip[t]:0);
            vec k=_mm512_mask_sub_epi8(v[j],~plus,v[j],_mm512_set1_epi8(8));
            vec x=reference[high][i+512*j],y=reference[high][i+512*j+256];
            if(_mm512_test_epi16_mask(_mm512_or_si512(x,y),_mm512_set1_epi16(255)) ||
               _mm512_cmpneq_epi8_mask(k,_mm512_or_si512(_mm512_srli_epi16(x,8),y))) return 0;
        }
    }
    return 1;
}
#endif

static __attribute__((noinline)) int count_odd(const vec *a,word prefix,unsigned high,int topmin,const vec *src){
    unsigned pending[256],num=0;
    vec tally[4]={0},sum[8]={0},lookup[4],bad=_mm512_setzero_si512();
    vec small=bad, visible=bad;
    for(int j=0;j<4;j++) lookup[j]=_mm512_set1_epi64(0x1001LL<<(j*16));
    for(unsigned i=0;i<256;i++){
        vec v[4];
        last8(a+i,v,&bad);
        /* Encoded byte = K+8-8*delta. The low three bits are exact.
           Byte < 8 is a certain correction, byte >= 16 needs replay. */
        vec any=_mm512_or_si512(_mm512_or_si512(v[0],v[1]),_mm512_or_si512(v[2],v[3]));
        if(_mm512_cmpge_epu8_mask(any,_mm512_set1_epi8(16))) pending[num++]=i;
        for(int j=0;j<4;j++){
            uint64_t mask=_mm512_cmplt_epu8_mask(v[j],_mm512_set1_epi8(8));
            certain[i+256*j]=mask;
            small=_mm512_mask_sub_epi8(small,mask,small,_mm512_set1_epi8(-1));
            vec x=_mm512_add_epi8(_mm512_shuffle_epi8(lookup[j],v[0]),_mm512_shuffle_epi8(lookup[j],v[1]));
            vec y=_mm512_add_epi8(_mm512_shuffle_epi8(lookup[j],v[2]),_mm512_shuffle_epi8(lookup[j],v[3]));
            tally[j]=_mm512_add_epi8(tally[j],_mm512_add_epi8(x,y));
        }
        if(i%3==2 || i==255) flush_bins(tally,sum);
        if(i%32==31){
            visible=ADD(visible,_mm512_maddubs_epi16(small,_mm512_set1_epi8(1)));
            small=_mm512_setzero_si512();
        }
    }
    if(_mm512_test_epi16_mask(bad,_mm512_set1_epi16(255))) return 0;
    for(int j=1;j<=7;j++) freq[j]+=_mm512_reduce_add_epi64(sum[j])>>(4*(j&1));
    vec actual=totals(prefix,src,high);
    vec diff=SUB(actual,visible);
    unsigned redo=_mm512_cmpneq_epi16_mask(diff,_mm512_setzero_si512());
    six_count+=_mm512_reduce_add_epi32(_mm512_madd_epi16(actual,_mm512_set1_epi16(1)));
    if(redo){
        memset(skip,0,sizeof skip);
        int16_t counts[32];
        _mm512_storeu_si512(counts,diff);
        for(unsigned m=redo;m;m&=m-1){
            unsigned l=__builtin_ctz(m);
            if(!repair(a,src,prefix,l+32*high,counts[l],topmin)) return 0;
        }
    }
#ifdef ODD_VERIFY
    if(!check_points(a,high,redo)) return 0;
#endif
    for(unsigned j=0;j<num;j++){
        unsigned i=pending[j];
        vec v[4];
        last8(a+i,v,&bad);
        for(unsigned k=0;k<4;k++){
            vec x=_mm512_subs_epu8(v[k],_mm512_set1_epi8(8));
            if(redo) x=_mm512_maskz_mov_epi8(~skip[i+256*k],x);
            if(!exceptions(x,prefix,WIDTH,i+k*512,high,topmin)) return 0;
        }
    }
    return 1;
}

#ifdef ALL_PIVOTS
static double gen_total, transform_total, count_total;
static int outside(int topmin,unsigned start_h,unsigned end_h){
#else
static int outside(int topmin){
#endif
    index_by_row();
    double prep=0,transform_time=0,count=0;
#ifdef ALL_PIVOTS
    if(start_h&255) build(start_h&~255u);
    for(unsigned h=start_h;h<end_h;h++){
#else
    for(unsigned h=2048;h<4096;h++){
#endif
        double start=now();
        unsigned M=(h^linear)&4095;
        uint64_t neg[4]={0};
        for(unsigned u=0;u<4;u++) for(unsigned l=0;l<64;l++)
            if(!singular((h<<16)|(u<<12)|lane(l))) neg[u]|=UINT64_C(1)<<l;
        if(!(h&1)){
            build(h);
            odd_pair(M,neg);
#ifdef ALL_PIVOTS
        }else if(h==start_h){
            /* A single prefix with pivot originally at bit zero. */
            uint64_t even[4];
            for(unsigned u=0;u<4;u++) even[u]=neg[u]^-(uint64_t)((linear>>16)&1);
            build(h-1);
            odd_pair(M^1,even);
#endif
        }
        prep+=now()-start;
        for(unsigned u=0;u<4;u++){
            vec *src=folded[h&1][u];
            word prefix=(h<<16)|(u<<12);
            if(nextra) contribute(prefix,M,WIDTH,neg[u],extra,nextra,src);
#ifdef ODD_VERIFY
            for(unsigned j=0;j<2;j++) memset(work[j],0,WIDTH*sizeof(vec));
            contribute(prefix,M,WIDTH,neg[u],beta,LINES,NULL);
            for(unsigned j=0;j<2;j++){
                transform(work[j],NULL,j,WIDTH);
                memcpy(reference[j],work[j],WIDTH*sizeof(vec));
            }
#endif
            for(unsigned j=0;j<2;j++){
                double t=now();
                blocks256(work[0],src,j,2048);
                double end=now();
                transform_time+=end-t;
                if(!count_odd(work[0],prefix,j,topmin,src)) return 0;
                count+=now()-end;
            }
        }
    }
#ifdef ALL_PIVOTS
    gen_total+=prep;
    transform_total+=transform_time;
    count_total+=count;
    return 1;
#else
    if(getenv("FPV"))
        fprintf(stderr,"six %ld hidden %ld repairs %ld pairs %ld dense %ld prep %.6f transform %.6f count %.6f\n",
                six_count,hidden,repaired,collisions,dense,prep,transform_time,count);
    return six_count==16777216L-16L*(LINES-offsets[WIDTH]);
#endif
}
