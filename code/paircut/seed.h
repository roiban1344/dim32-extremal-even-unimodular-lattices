/* Replace the first standard vectors with a mod-2 independent clique
   of minimal lines with pairwise absolute inner product two. */
static int add32(word *p, word x){
    while(x){
        int i=__builtin_ctz(x);
        if(!p[i]){ p[i]=x; return 1; }
        x^=p[i];
    }
    return 0;
}

static int seed(void){
    word piv[N]={0};
    long product[PL][N];
    int n=0;
    for(int v=0;v<LINES && n<DEPTH;v++){
        const int8_t *x=X+v*N;
        int i=0;
        for(;i<n;i++){
            long dot=0;
            for(int j=0;j<N;j++) dot+=product[i][j]*x[j];
            if(dot!=2 && dot!=-2) break;
        }
        if(i!=n) continue;
        word y=0;
        for(int j=0;j<N;j++) y|=(word)(x[j]&1)<<j;
        if(!add32(piv,y)) continue;
        for(int j=0;j<N;j++){
            long s=0;
            for(int k=0;k<N;k++) s+=G[j][k]*x[k];
            product[n][j]=s;
        }
        basis[n++]=y;
    }
    if(!n) return 0;
    if(getenv("FPV")) fprintf(stderr,"seed %d\n",n);
    for(int i=0;i<N;i++) if(add32(piv,1u<<i)) basis[n++]=1u<<i;
    for(int i=0;i<N;i++){
        dual[i]=0;
        for(word u=basis[i];u;u&=u-1){
            int j=__builtin_ctz(u);
            for(int k=0;k<N;k++) dual[i]^=(word)(G[k][j]&1)<<k;
        }
    }
    return n==N;
}

static void highest_first(void){
    for(int j=0;j<N;j+=16) for(int i=0;i<8;i++){
        int lo=j+i, hi=j+15-i;
        word t=basis[lo]; basis[lo]=basis[hi]; basis[hi]=t;
        t=dual[lo]; dual[lo]=dual[hi]; dual[hi]=t;
    }
}
