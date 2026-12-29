/* Provisional values in 0..3 could be omitted using direct bins
   4..7 instead of the four projections. Count whole-vector skips too. */
static long blocks[3], safe[3], exact[3], full[3], possible[3];
static void report_bounds(void){
    for(int j=0;j<3;j++)
        fprintf(stderr,"width %d blocks %ld bound %ld exact %ld vectors %ld bound32 %ld exact32 %ld\n",
                8>>j,blocks[j]*32,safe[j],exact[j],blocks[j],full[j],possible[j]);
}

static void probe(const vec *a){
    vec t[8],out[8];
    for(int i=0;i<8;i++) out[i]=t[i]=a[256*i];
    radix8(out,1);
    for(unsigned j=0;j<3;j++){
        for(unsigned b=0;b<(1u<<j);b++){
            vec radius=_mm512_abs_epi16(SUB(t[b],_mm512_set1_epi16(2432)));
            unsigned small=~0u;
            for(unsigned k=b;k<8;k+=1u<<j){
                if(k!=b) radius=_mm512_adds_epu16(radius,_mm512_abs_epi16(t[k]));
                small&=_mm512_cmple_epu16_mask(SUB(out[k],_mm512_set1_epi16(2048)),_mm512_set1_epi16(768));
            }
            unsigned ok=_mm512_cmple_epu16_mask(radius,_mm512_set1_epi16(384));
            if(ok&~small) abort();
            blocks[j]++;
            safe[j]+=__builtin_popcount(ok);
            exact[j]+=__builtin_popcount(small);
            full[j]+=ok==~0u;
            possible[j]+=small==~0u;
        }
        unsigned d=1u<<j;
        for(unsigned i=0;i<8;i++) if(!(i&d)) PAIR(t[i],t[i+d]);
    }
}
