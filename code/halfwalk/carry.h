#include "packed.h"
// All coordinates in the cache use the input basis of the last accepted neighbour.
// B generates the common sublattice in the new basis. D/2 maps old to new.
static long target[N][N], Bmat[N][N], Dmat[N][N];
static int8_t previous[LINES*N];
static word positions[LINES];
static int occupied[1<<18];

static void read_matrix(long m[N][N], int limit){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++)
        if(scanf("%ld",&m[i][j])!=1 || m[i][j]<-limit || m[i][j]>limit) exit(2);
}

// Find the unique nonzero vector killed by B times the basis change modulo 2.
static word kernel(long a[N][N]){
    word pivot[N]={0}, source[N]={0}, answer=0;
    for(int j=0;j<N;j++){
        word x=0, y=1u<<j;
        for(int i=0;i<N;i++) x|=(word)(a[i][j]&1)<<i;
        while(x){
            int k=__builtin_ctz(x);
            if(!pivot[k]) { pivot[k]=x; source[k]=y; break; }
            x^=pivot[k]; y^=source[k];
        }
        if(!x){ if(answer) exit(2); answer=y; }
    }
    if(!answer) exit(2);
    return answer;
}

static void map_lines(long a[N][N],int divisor,const int8_t *src,int n,int append){
    _Alignas(64) int16_t tr[N/2][2*N];
    word lift=0;
    for(int i=0;i<N;i++){
        word odd=0;
        for(int j=0;j<N;j++){
            if(a[i][j]<-32767 || a[i][j]>32767) exit(2);
            tr[j/2][2*i+(j&1)]=(int16_t)a[i][j];
            odd |= (word)(a[i][j]&1)<<j;
        }
        if(odd) lift=odd;
    }
    for(int r=0;r<n;r++){
        const int8_t *x=src+r*N;
        if(append){
            __m256i bytes=_mm256_loadu_si256((void*)x);
            word mask=(word)_mm256_movemask_epi8(_mm256_slli_epi16(bytes,7));
            if(__builtin_parity(mask&lift)) continue;
        }
        __m512i low=_mm512_setzero_si512(), high=low;
        for(int j=0;j<N/2;j++){
            uint32_t pair=(uint16_t)x[2*j] | ((uint32_t)(uint16_t)x[2*j+1]<<16);
            __m512i c=_mm512_set1_epi32((int)pair);
            low=_mm512_add_epi32(low,_mm512_madd_epi16(c,_mm512_load_si512(tr[j])));
            high=_mm512_add_epi32(high,_mm512_madd_epi16(c,_mm512_load_si512(tr[j]+32)));
        }
        int v[N];
        _mm512_storeu_si512(v,low); _mm512_storeu_si512(v+16,high);
        if(divisor==2){
            int odd=0;
            for(int i=0;i<N;i++) odd|=v[i];
            if(odd&1){ if(append) continue; exit(2); }
        }
        for(int i=0;i<N;i++){
            v[i]/=divisor;
            if(v[i]<-127 || v[i]>127) exit(2);
        }
        if(append) { if(nX>=LINES) exit(2); addvec(v); }
        else for(int i=0;i<N;i++) X[r*N+i]=(int8_t)v[i];
    }
}

// A complete shell certificate, including cache hits. No floating point in these tests.
static void check_shell(void){
    if(nX!=LINES) exit(2);
    __m512i row[N];
    for(int i=0;i<N;i++){
        int16_t t[N];
        for(int j=0;j<N;j++) t[j]=(int16_t)target[i][j];
        row[i]=_mm512_loadu_si512(t);
    }
    for(int r=0;r<LINES;r++){
        int8_t *v=X+r*N;
        __m256i bytes=_mm256_loadu_si256((void*)v);
        word a=(word)_mm256_movemask_epi8(_mm256_slli_epi16(bytes,7));
        unsigned idx=(a*2654435761u)>>14;
        while(occupied[idx]){
            if(positions[occupied[idx]-1]==a) exit(2);
            idx=(idx+1)&((1u<<18)-1);
        }
        positions[r]=a; occupied[idx]=r+1;
        __m512i z=_mm512_setzero_si512();
        for(int i=0;i<N;i++) z=_mm512_add_epi16(z,_mm512_mullo_epi16(row[i],_mm512_set1_epi16(v[i])));
        if(_mm512_reduce_add_epi32(_mm512_madd_epi16(z,_mm512_cvtepi8_epi16(bytes)))!=4) exit(2);
    }
}

int main(int argc, char **argv){
    if(argc!=2) return 2;
    int reuse;
    if(scanf("%d",&reuse)!=1) return 2;
    read_matrix(target,64);
    for(int i=0;i<N;i++){
        long sum=0;
        for(int j=0;j<N;j++) sum+=labs(target[i][j]);
        if(sum>255) return 2;
    }
    double t=now();
    if(reuse){
        read_matrix(Dmat,65535);
        read_matrix(Bmat,4096);
        FILE *f=fopen(argv[1],"rb");
        if(!f || fread(previous,1,sizeof previous,f)!=sizeof previous || fclose(f)) return 2;
        long tmp[N][N]={0};
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++)
            tmp[i][j]+=target[i][k]*Bmat[k][j];
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++)
            G[i][j]+=Bmat[k][i]*tmp[k][j];
    }else memcpy(G,target,sizeof G);
    select_basis(10);
    long A[N][N]={0};
    if(reuse){
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++){
            if(labs(UB[k][j])>65535) return 2;
            A[i][j]+=Bmat[i][k]*UB[k][j];
        }
        shift=kernel(A);
    }else memcpy(A,UB,sizeof A);
    double t1=now();
    long nodes=reuse?packed_tree():blocked_enum(4.0);
    double t2=now();
    int fresh=nX;
    map_lines(A,reuse?2:1,X,nX,0);
    if(reuse) map_lines(Dmat,2,previous,LINES,1);
    check_shell();
    if(reuse){
        memcpy(G,target,sizeof G);
        select_basis(10);
    }
    FILE *out=fopen(argv[1],"wb");
    if(!out || fwrite(X,N,LINES,out)!=LINES || fclose(out)) return 2;
    int pick=-1;
    for(int j=0;j<16;j++){
        word a;
        if(scanf("%u",&a)!=1 || !a) return 2;
        int w=0;
        for(int i=0;i<LINES;i++) w+=1-2*__builtin_parity(a&positions[i]);
        if(w==-288 || w==9952){pick=j;break;}
        if(w < -288 || w>256*32-288 || (w+288)%256) return 2;
    }
    if(!prepare()) return 2;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) UB[i][j]=i==j;
    fprintf(stderr,"%d %d %ld %.6f %.6f %.6f\n",pick,fresh,nodes,t1-t,t2-t1,now()-t2);
    all_pivots(66);
    return 2;
}
