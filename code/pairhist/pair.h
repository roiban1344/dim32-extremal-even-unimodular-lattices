/* For each pair only M=max(k0,k1) is needed. Bits 0..2 of the index
   contain M, bits 3..5 their sum, both mod 8. VPERMB ignores bits 6..7. */
static vec votes[2];
static void setup_pairs(void){
    for(unsigned j=0;j<2;j++){
        uint8_t t[64];
        for(unsigned i=0;i<64;i++){
            unsigned m=i&7, n=((i>>3)-m)&7;
            unsigned b=2*j;
            t[i]=((code4[m]>>b)&1)+((code4[n]>>b)&1)
                 +16*(((code4[m]>>(b+1))&1)+((code4[n]>>(b+1))&1));
        }
        votes[j]=_mm512_loadu_si512(t);
    }
}

static inline __attribute__((always_inline)) int paired(const vec *a,vec *tally,vec *bad,
                                                         unsigned mask,unsigned i,unsigned j){
    vec x[4],code[4],big=_mm512_setzero_si512();
    for(unsigned k=0;k<4;k++) x[k]=a[256*k];
    PAIR(x[0],x[1]); PAIR(x[2],x[3]); PAIR(x[0],x[2]); PAIR(x[1],x[3]);
    for(unsigned k=0;k<4;k++){
        unsigned r=i+256*k;
        vec mid=ADD(axes[0][j][_pext_u32(r,mask)],axes[1][j][_pext_u32(r,~mask)]);
        vec m=ADD(mid,_mm512_abs_epi16(x[k]));
        big=_mm512_or_si512(big,m);
        *bad=_mm512_or_si512(*bad,ADD(mid,mid));
        vec bits=_mm512_set1_epi16(0x3800);
        code[k]=_mm512_ternarylogic_epi32(bits,_mm512_slli_epi16(mid,4),m,0xca);
    }
    *bad=_mm512_or_si512(*bad,big);
    vec u=_mm512_or_si512(_mm512_srli_epi16(code[0],8),code[1]);
    vec v=_mm512_or_si512(_mm512_srli_epi16(code[2],8),code[3]);
    for(int k=0;k<2;k++){
        vec p=_mm512_permutexvar_epi8(u,votes[k]);
        vec q=_mm512_permutexvar_epi8(v,votes[k]);
        tally[k]=_mm512_add_epi8(tally[k],_mm512_add_epi8(p,q));
    }
    return _mm512_cmpge_epu16_mask(big,_mm512_set1_epi16(2048))!=0;
}
