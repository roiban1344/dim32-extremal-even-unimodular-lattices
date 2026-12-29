/* Exact short-vector enumeration for 8 C^{-1} in an integral reduced basis.
   Input A is the upper triangle of fraction-free elimination. */
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>

enum { N=20, MAX=32768 };
typedef __int128 wide;
static int n,k,sz;
static int64_t a[N][N];
static int x[N], change[N][N], smith[N][N], mod[N], target[MAX], seen[MAX];
static long leaves, emitted;

static int number(int limit){
    long long v;
    if(scanf("%lld",&v)!=1 || v < -limit || v>limit) exit(2);
    return (int)v;
}

static void emit(int norm){
    if(!norm) return;
    ++leaves;
    if(norm>28 && norm!=32) return;
    unsigned idx=0;
    for(int i=0;i<k;i++){
        int s=0;
        for(int j=0;j<n;j++) s+=smith[i][j]*x[j];
        idx=idx*mod[i]+((unsigned)s & (mod[i]-1));
    }
    if(!idx){
        if(norm!=32) exit(3); /* C itself has minimum at least 4. */
    }else{
        if(norm==32) return;
        if(norm<target[idx]) exit(4);
        if(norm!=target[idx]) return;
    }
    seen[idx]=1;
    /* All signs of the R component will be used, so retain just one
       orientation of each C line. 27/8 would require r of norm 5/8. */
    if(norm==27) return;
    int last=n-1;
    while(!x[last]) last--;
    if(x[last]<0) return;
    int8_t row[N+2]={0};
    row[0]=(int8_t)(idx&255);
    row[1]=(int8_t)(idx>>8);
    for(int i=0;i<n;i++){
        int t=0;
        for(int j=0;j<n;j++) t+=change[i][j]*x[j];
        if(t < -127 || t>127) exit(5);
        row[2+i]=(int8_t)t;
    }
    if(fwrite(row,1,sizeof row,stdout)!=sizeof row) exit(6);
    ++emitted;
}

static void visit(int i,int64_t remaining){
    int64_t d=a[i][i], prev=i?a[i-1][i-1]:1;
    int64_t shift=0;
    for(int j=i+1;j<n;j++) shift+=a[i][j]*x[j];
    wide bound=(wide)remaining*prev;
    int64_t center=-shift/d + (shift%d < 0); /* ceil(-shift/d) */
    if(center < -1024 || center>1024) exit(7);
    for(int sign=1;sign>=-1;sign-=2){
        for(int z=(int)center-(sign<0);;z+=sign){
            wide t=(wide)d*z+shift, diff=bound-t*t;
            if(diff<0) break;
            if(z < -1024 || z>1024) exit(7);
            x[i]=z;
            /* Schur complement times the previous leading minor. */
            if(diff % d || diff/d > 32*prev) exit(9);
            int64_t next=(int64_t)(diff/d);
            if(i) visit(i-1,next);
            else emit(32-(int)next);
        }
    }
}

int main(void){
    k=number(13);
    if(k!=12 && k!=13) return 2;
    n=32-k;
    sz=1<<(k+2);
    for(int i=0;i<n;i++) for(int j=0;j<n;j++){
        long long v;
        if(scanf("%lld",&v)!=1 || v<-(1LL<<48) || v>(1LL<<48) || (i==j && v<=0)) return 2;
        a[i][j]=v;
    }
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) change[i][j]=number(4096);
    int size=1;
    for(int i=0;i<k;i++){
        mod[i]=number(8);
        if(mod[i]<2 || (mod[i]&(mod[i]-1)) || size>sz/mod[i]) return 2;
        size*=mod[i];
        for(int j=0;j<n;j++) smith[i][j]=number(8);
    }
    if(size!=sz) return 2;
    for(int i=0;i<sz;i++) target[i]=number(32);
    visit(n-1,32*a[n-1][n-1]);
    for(int i=1;i<sz;i++) if(target[i]<=28 && !seen[i]) return 8;
    fprintf(stderr,"dual %ld retained %ld\n",leaves,emitted);
    return fflush(stdout)!=0;
}
