/* Permute an entire hyperbolic pair. The high bit of the
   12-bit affine constraint can now be used for every pivot. */
static inline word exchange(word x,unsigned j){
    word t=((x>>j)^(x>>11))&0x10001u;
    return x^(t<<j)^(t<<11);
}
static void move_pivot(unsigned j){
    if(j==11) return;
    for(int i=0;i<LINES;i++) beta[i]=exchange(beta[i],j);
    linear=exchange(linear,j);
    for(unsigned i=0;i<=16;i+=16){
        word t=basis[i+j];
        basis[i+j]=basis[i+11];
        basis[i+11]=t;
    }
}

/* M=0 has no pivot. The 4096-point transform is already available.
   Also count the norm-six positions on the unused q=1 lanes. */
static int flat(int topmin){
    word h=linear&4095;
    for(unsigned u=0;u<4;u++){
        word prefix=(h<<16)|(u<<12);
        uint64_t neg=0;
        for(unsigned l=0;l<64;l++)
            if(!singular(prefix|lane(l))) neg|=UINT64_C(1)<<l;
        memset(work,0,sizeof work);
        contribute(prefix,0,0,neg,beta,LINES,NULL);
        for(int j=0;j<2;j++){
            transform(work[j],NULL,j,B);
            unsigned mask=neg>>(32*j);
            for(unsigned i=0;i<B;i++){
                vec v=work[j][i];
                unsigned keep=_mm512_cmpeq_epi16_mask(v,_mm512_set1_epi16(2304));
                unsigned zero=_mm512_cmpeq_epi16_mask(v,_mm512_set1_epi16(256));
                if(mask&~(keep|zero)) return 0;
                six_count+=__builtin_popcount(mask&keep);
            }
        }
        if(!collect(B,prefix,0,neg,work,topmin)) return 0;
    }
    return 1;
}

static int all_pivots(int topmin){
    for(int j=11;j>=0;j--){
        unsigned size=1u<<j;
        move_pivot(j);
        unsigned start=(WIDTH^(linear&4095))&-size;
        if(!setup() || !byteok || !outside(topmin,start,start+size)) return 0;
        move_pivot(j);
    }
    if(!flat(topmin)) return 0;
    if(getenv("FPV"))
        fprintf(stderr,"six %ld hidden %ld repairs %ld pairs %ld dense %ld prep %.6f transform %.6f count %.6f\n",
                six_count,hidden,repaired,collisions,dense,gen_total,transform_total,count_total);
    return six_count==32378880;
}
