// Lift one fixed class modulo 2 of a basis of the intersection.
// Transpose the live coordinates so each lane follows a separate partial vector.
enum { CAP = 96 };
struct frontier {
    _Alignas(64) float c[N][CAP], len[CAP];
    _Alignas(64) unsigned path[N/4][CAP];
};
static struct frontier frontier[N];
static float coef[N][N], weight[N];
static long partial;

static void descend(int i,int count){
    struct frontier *src=&frontier[i];
    int n=0;
    const int odd=(shift>>i)&1;
    for(int j=0;j<count;j+=16){
        unsigned mask=count-j>=16 ? 65535u : (1u<<(count-j))-1;
        __m512 cost=_mm512_load_ps(src->len+j);
        __m512 c=_mm512_load_ps(src->c[i]+j);
        __m512 extra=_mm512_sub_ps(_mm512_set1_ps(16.003f),cost);
        __m512 rad=_mm512_sqrt_ps(_mm512_mul_ps(_mm512_max_ps(extra,_mm512_setzero_ps()),
                                                 _mm512_set1_ps(1.f/weight[i])));
        __m512 left=_mm512_sub_ps(_mm512_sub_ps(c,rad),_mm512_set1_ps(odd));
        __m512 lo=_mm512_ceil_ps(_mm512_mul_ps(left,_mm512_set1_ps(0.5f)));
        __m512 z=_mm512_fmadd_ps(lo,_mm512_set1_ps(2),_mm512_set1_ps(odd));
        // Fix sign at the last odd coordinate; coordinates after it may be nonzero.
        if(i==31-__builtin_clz(shift)) z=_mm512_max_ps(z,_mm512_set1_ps(1));
        __m512 hi=_mm512_add_ps(c,rad);
        while((mask &= _mm512_cmp_ps_mask(z,hi,_CMP_LE_OQ))){
            int add=__builtin_popcount(mask);
            partial+=add;
            if(_mm512_mask_cmp_ps_mask(mask,_mm512_abs_ps(z),_mm512_set1_ps(127),_CMP_GT_OQ)) exit(2);
            __m512i codes=_mm512_and_si512(_mm512_cvttps_epi32(z),_mm512_set1_epi32(255));
            codes=_mm512_sllv_epi32(codes,_mm512_set1_epi32((i&3)*8));
            if((i&3)!=3) codes=_mm512_or_si512(codes,_mm512_load_si512(src->path[i/4]+j));
            if(!i){
                uint32_t a[16];
                _mm512_storeu_si512(a,codes);
                for(unsigned u=mask;u;u&=u-1){
                    int k=__builtin_ctz(u);
                    int8_t v[N];
                    memcpy(v,&a[k],4);
                    for(int h=1;h<8;h++) memcpy(v+4*h,&src->path[h][j+k],4);
                    int x[N];
                    for(int h=0;h<N;h++) x[h]=v[h];
                    if(nX>=73440) exit(2);
                    addvec(x);
                }
            }else{
                struct frontier *dst=&frontier[i-1];
                _mm512_storeu_si512(dst->path[i/4]+n,_mm512_maskz_compress_epi32(mask,codes));
                for(int h=i/4+1;h<8;h++)
                    _mm512_storeu_si512(dst->path[h]+n,_mm512_maskz_compress_epi32(mask,_mm512_load_si512(src->path[h]+j)));
                __m512 d=_mm512_sub_ps(z,c);
                __m512 val=_mm512_fmadd_ps(_mm512_mul_ps(d,d),_mm512_set1_ps(weight[i]),cost);
                _mm512_storeu_ps(dst->len+n,_mm512_maskz_compress_ps(mask,val));
                for(int h=0;h<i;h++){
                    __m512 next=_mm512_fnmadd_ps(z,_mm512_set1_ps(coef[i][h]),_mm512_load_ps(src->c[h]+j));
                    _mm512_storeu_ps(dst->c[h]+n,_mm512_maskz_compress_ps(mask,next));
                }
                n+=add;
                if(n>CAP-16){ descend(i-1,n); n=0; }
            }
            z=_mm512_add_ps(z,_mm512_set1_ps(2));
        }
    }
    if(n) descend(i-1,n);
}

static long packed_tree(void){
    double q[N][N];
    for(int i=0;i<N;i++) for(int j=i;j<N;j++){
        double s=G[i][j];
        for(int k=0;k<i;k++) s-=q[k][i]*q[k][j]*q[k][k];
        if(j==i){
            if(!(s>0.01 && s<256)) exit(2);
            weight[i]=q[i][i]=s;
        }else{
            coef[j][i]=q[i][j]=s/q[i][i];
            if(!(fabs(q[i][j])<4)) exit(2);
        }
    }
    descend(31,1);
    return 1+2*partial-nX;
}
