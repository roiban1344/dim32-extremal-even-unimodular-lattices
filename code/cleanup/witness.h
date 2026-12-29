/* 選んだ基底での剰余類 id から、元の入力基底での証人候補を返す。
   出力は必ず呼出側で Gram と照合する。 */
#ifdef NEXT
#include "choose.h"
#endif
#define TABLE_SIZE (1u<<18)
static int witness_m;   /* pairs of the class (66 or 78), printed first: the caller checks the class has k(m) lines */
static int table[TABLE_SIZE];

static unsigned slot(word a){
    unsigned t=(a*2654435761u)>>14;
    while(table[t] && masks[table[t]-1]!=a) t=(t+1)&(TABLE_SIZE-1);
    return t;
}
static void witness(word id){
    if(!id) exit(2);
    for(int i=0;i<N;i++) for(int j=0;j<N;j++)
        if(UB[i][j]<-262143 || UB[i][j]>262143) exit(2);
    for(int i=0;i<LINES;i++) table[slot(masks[i])]=i+1;
    int E[12][N], used=0;
    for(int i=0;i<LINES;i++){
        int j=table[slot(id^masks[i])]-1;
        if(j<=i) continue;
        for(int sign=-1;sign<=1;sign+=2){
            int x[N];
            for(int k=0;k<N;k++) x[k]=X[N*i+k]+sign*X[N*j+k];
            for(int k=N-1;k>=0;k--) if(x[k]){
                if(x[k]<0) for(int h=0;h<N;h++) x[h]=-x[h];
                break;
            }
            int t=0;
            while(t<used && memcmp(E[t],x,sizeof x)) t++;
            if(t!=used) continue;
            memcpy(E[used++],x,sizeof x);
            if(used==12){
#ifdef NEXT
                printf("%d\n",choose_next());
#endif
                printf("%d\n",witness_m);
                /* UB の列が選んだ基底。内積の絶対値は 32*256*262143 以下。 */
                for(int r=0;r<used;r++) for(int u=0;u<N;u++){
                    long z=0;
                    for(int v=0;v<N;v++) z+=UB[u][v]*E[r][v];
                    printf("%ld%c",z,u==N-1?'\n':' ');
                }
                exit(0);
            }
        }
    }
    exit(2);
}
