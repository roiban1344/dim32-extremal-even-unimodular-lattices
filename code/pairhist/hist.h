/* Project the eight residues onto four binary functions. 0 contributes
   nothing. Each byte holds two four-bit counters. */
static const unsigned code4[8]={0,7,9,4,10,3,12,2};
static long votes4[4];
static inline __attribute__((always_inline)) void vote4(vec *tally,const vec *v){
    for(int j=0;j<2;j++){
        vec lookup=_mm512_set1_epi64(j?0x0011001001100100LL:0x1000111000011100LL);
        vec x=_mm512_add_epi8(_mm512_shuffle_epi8(lookup,v[0]),_mm512_shuffle_epi8(lookup,v[1]));
        vec y=_mm512_add_epi8(_mm512_shuffle_epi8(lookup,v[2]),_mm512_shuffle_epi8(lookup,v[3]));
        tally[j]=_mm512_add_epi8(tally[j],_mm512_add_epi8(x,y));
    }
}
static inline __attribute__((always_inline)) void drain4(vec *tally,vec *sum){
    for(int j=0;j<2;j++){
        vec lo=_mm512_and_si512(tally[j],_mm512_set1_epi8(15));
        sum[2*j]=_mm512_add_epi64(sum[2*j],_mm512_sad_epu8(lo,_mm512_setzero_si512()));
        sum[2*j+1]=_mm512_add_epi64(sum[2*j+1],_mm512_sad_epu8(tally[j],lo));
        tally[j]=_mm512_setzero_si512();
    }
}
static inline void finish4(vec *sum){
    for(int j=0;j<4;j++) votes4[j]+=_mm512_reduce_add_epi64(sum[j])>>(4*(j&1));
}

/* Invert the three binomial moments and four projections. freq[1..7]
   currently contains the slow prefixes and the negative alias corrections. */
static int restore(void){
    static const long adj[7][7]={
        {162,14,-27,-197,-483,-501,-141},
        {-353,284,-111,-357,392,318,-240},
        {-593,301,-71,350,315,-72,535},
        {-78,31,13,510,-560,128,-385},
        {191,-298,138,-465,91,183,381},
        {431,-315,98,-153,168,-446,-394},
        {-275,253,-124,152,-67,190,145}
    };
    long b[7]={2422418400L,1485507600L,648842400L};
    for(long k=8;k<=23;k++){
        b[0]-=k*freq[k];
        b[1]-=k*(k-1)/2*freq[k];
        b[2]-=k*(k-1)*(k-2)/6*freq[k];
    }
    for(int j=0;j<4;j++){
        b[3+j]=votes4[j];
        for(int k=1;k<=7;k++) if((code4[k]>>j)&1) b[3+j]+=freq[k];
    }
    long remaining=(1L<<31)+(1L<<15)-1-LINES;
    for(int i=0;i<7;i++){
        long t=0;
        for(int j=0;j<7;j++) t+=adj[i][j]*b[j];
        if(t%1019 || t>0) return 0;
        freq[i+1]=t/(-1019);
    }
    for(int k=1;k<=23;k++) remaining-=freq[k];
    return remaining>=0;
}
