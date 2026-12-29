/* The Gram decomposition is shared with #44. trans[j][k]=q[k][j] for k<j.
   Row i of c holds -sum_{j>i} q[k][j]*x[j], for k<=i. */
#ifndef BATCH
#define BATCH 32
#endif
#if BATCH < 4 || BATCH % 4
#error "BATCH must be a positive multiple of 4"
#endif
struct point {
    _Alignas(64) double c[N];
    int tz;
    int8_t x[N];
};
static double trans[N][N];
static double diag[N];
static struct point batch[N][BATCH];
static long visits;
static _Alignas(64) double centres[N][BATCH];
static _Alignas(64) double length2[N][BATCH];
static double radius;

static void expand(int i, int size){
    struct point *src=batch[i];
    int left[BATCH],right[BATCH];
    const double w=diag[i];
    /* A partial last group reads allocated, initialized slots only. Its
       extra lanes are discarded, so they never enter the tree. */
    for(int j=0;j<size;j+=4){
        __m256d l=_mm256_load_pd(&length2[i][j]);
        __m256d c=_mm256_load_pd(&centres[i][j]);
        __m256d r=_mm256_sub_pd(_mm256_set1_pd(radius),l);
        r=_mm256_max_pd(r,_mm256_setzero_pd());
        __m256d t=_mm256_sqrt_pd(_mm256_div_pd(r,_mm256_set1_pd(w)));
        _mm_storeu_si128((__m128i*)(left+j),_mm256_cvttpd_epi32(_mm256_ceil_pd(_mm256_sub_pd(c,t))));
        _mm_storeu_si128((__m128i*)(right+j),_mm256_cvttpd_epi32(_mm256_floor_pd(_mm256_add_pd(c,t))));
    }
    int n=0;
    for(int j=0;j<size;j++){
        const struct point *in=src+j;
        int lo=left[j],hi=right[j];
        if(in->tz && lo<(i==0)) lo=(i==0);
        for(int z=lo;z<=hi;z++){
            double d=z-in->c[i], li=length2[i][j]+w*d*d;
            /* Count the successful test and the eventual failed test of
               the child loop. A leaf has no child loop. */
            visits+=i ? 2 : 1;
            if(i==0){
                if(li>1e-6){
                    int x[N];
                    x[0]=z;
                    for(int k=1;k<N;k++) x[k]=in->x[k];
                    addvec(x);
                }
            }else{
                struct point *out=batch[i-1]+n;
                memcpy(out->x,in->x,sizeof(out->x));
                out->x[i]=(int8_t)z;
                length2[i-1][n]=li;
                out->tz=in->tz && z==0;
                for(int k=0;k<((i+7)&~7);k++) out->c[k]=in->c[k]-trans[i][k]*z;
                centres[i-1][n]=out->c[i-1];
                if(++n==BATCH){ expand(i-1,n); n=0; }
            }
        }
    }
    if(n) expand(i-1,n);
}
static long blocked_enum(double bound){
    static double q[N][N];
    for(int i=0;i<N;i++) for(int j=i;j<N;j++){
        double s=G[i][j];
        for(int k=0;k<i;k++) s-=q[k][i]*q[k][j]*q[k][k];
        if(j==i) diag[i]=q[i][i]=s;
        else trans[j][i]=q[i][j]=s/q[i][i];
    }
    radius=bound+1e-6;
    visits=0;
    batch[N-1][0].tz=1;
    expand(N-1,1);
    return 1+visits;
}
