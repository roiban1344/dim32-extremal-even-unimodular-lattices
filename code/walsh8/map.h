/* Each record has 32 signed bytes. Its highest differing index decides. */
static int cmp32(const void *a,const void *b){
    __m256i x=_mm256_loadu_si256((const __m256i*)a);
    __m256i y=_mm256_loadu_si256((const __m256i*)b);
    unsigned diff=~(unsigned)_mm256_movemask_epi8(_mm256_cmpeq_epi8(x,y));
    if(!diff) return 0;
    int i=31-__builtin_clz(diff);
    return ((const int8_t*)a)[i]-((const int8_t*)b)[i];
}

static int map_back(void){
    _Alignas(64) int coeff[N][N];
    for(int j=0;j<N;j++) for(int i=0;i<N;i++){
        if(UB[i][j]>262143 || UB[i][j]<-262143) return unselect();
        coeff[j][i]=(int)UB[i][j];
    }
    for(int v=0;v<nX;v++){
        int8_t *x=X+(size_t)v*N;
        int z[N]={0};
        for(int j=0;j<N;j++){
            int xj=x[j];
            for(int i=0;i<N;i++) z[i]+=coeff[j][i]*xj;
        }
        int sg=1;
        for(int i=N-1;i>=0;i--) if(z[i]){sg=z[i]>0?1:-1;break;}
        for(int i=0;i<N;i++){
            if(z[i]<-127 || z[i]>127) return 1;
            x[i]=(int8_t)(sg*z[i]);
        }
    }
    qsort(X,nX,N,cmp32);
    memcpy(G,G0,sizeof G0);
    return 0;
}
