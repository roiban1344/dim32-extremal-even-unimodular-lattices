// (descent-driver copy: any group size, rows = 12 sel + c_s + |stab| as uint16)
// k=12 glue orbits: orderly generation over Stab_{O(C)/±1}(t) of 12-sets of canonical reps c (2c=t), sqrt2 D12 frame.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define NA 16384
#define K 12
#define INF 0xFFFF
#define MAXG (1<<24)
static int16_t qC[NA], mC[NA]; static int H, T;
static int nc, cand[4096], NG=1, useG=1; static uint16_t *perm;
#define W 16
static uint64_t adj[1024][W];
static inline int add(int x,int y){ return ((x&~H)+(y&~H))^((x^y)&H); }
static inline int bden(int x,int y){ int v=((qC[add(x,y)]-qC[x]-qC[y])%8+8)%8; return (v/2)%4; }
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rng=88172645463325252ULL; static inline uint64_t xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static int sel[K+1], val[K+1]; static uint64_t cnd[K+1][W]; static uint16_t **dg;
static int sums[7][2000]; static int nsum[7]; static int savelen[K+1][7];
static double wcur=1, nodew[K+2], wt[K+2], leaves=0, orbits=0, cosets=0, *stabhist;
static FILE*fout=0;
static int try_child(int j,int s){
  wt[j+1]+=wcur;
  if(useG){ uint16_t *d=dg[j], *nd=dg[j+1];
    for(int g=0;g<NG;g++){ uint16_t gs=perm[(size_t)g*nc+s];
      if(d[g]==INF){ if(gs<s) return 0; nd[g]=(gs==s?INF:s); continue; }
      if(gs<d[g]) return 0;
      if(gs==d[g]){ int A[K+1],B[K+1],n=j+1; for(int i=0;i<j;i++){A[i]=sel[i];B[i]=perm[g*nc+sel[i]];} A[j]=s; B[j]=gs;
        for(int i=1;i<n;i++){int x=B[i],k=i-1; while(k>=0&&B[k]>x){B[k+1]=B[k];k--;} B[k+1]=x;}
        int r=INF; for(int i=0;i<n;i++) if(A[i]!=B[i]){ if(B[i]<A[i]) return 0; r=A[i]; break; } nd[g]=r;
      } else nd[g]=d[g]; } }
  int x=cand[s]; for(int k=0;k<=6;k++) savelen[j][k]=nsum[k];
  for(int k=(j<6?j:6);k>=0;k--){ int need=16-2*(k+1); int n=savelen[j][k];
    for(int i=0;i<n;i++){ int y=add(sums[k][i],x);
      if(k>=2 && (mC[y]<need || mC[add(y,T)]<need)){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; return 0; }
      if(k+1<=6) sums[k+1][nsum[k+1]++]=y; } }
  int pc=0; for(int w=0;w<W;w++){ uint64_t m=cnd[j][w]&adj[s][w]; int b=w*64; uint64_t gt=(b+63<=s)?0:(b>s?~0ULL:(~0ULL<<(s-b+1))); m&=gt; cnd[j+1][w]=m; pc+=__builtin_popcountll(m); }
  if(pc<K-(j+1)){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; return 0; }
  sel[j]=s; val[j]=x; return 1;
}
static void undo(int j){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; }
static int cs_fast(int*out){ int S=0; for(int i=0;i<K;i++) S=add(S,val[i]);
  // halve: S must be 2x. fields: bits 13-12 (Z/4), 11-10 (Z/4), 9..0 (F2)
  if(S&0x3FF) return 0; if(S&0x1000) return 0; if(S&0x400) return 0;
  int x0=((S>>13)&1)<<12 | ((S>>11)&1)<<10; int n=0;
  for(int y=0;y<4096;y++){ int z=((y>>11)&1)<<13 | ((y>>10)&1)<<11 | (y&0x3FF); int x=add(x0,z);
    if(qC[x]!=2) continue; int g=1; for(int i=0;i<K&&g;i++) if(bden(x,val[i])!=3) g=0; if(g) out[n++]=x; }
  return n; }
static int gray_check(int cs){ int x=cs; int in[K]={0};
  for(int m=0;m<(1<<K);m++){ if(m){ int i=__builtin_ctz(m); int y=add(val[i],T); /* -c = c+t */ if(in[i]){ x=add(x,val[i]); in[i]=0;} else { x=add(x,y); in[i]=1; } }
    if(mC[x]<10||mC[add(x,T)]<6) return 0; } return 1; }
static void leaf(){ int o[4096]; int no=cs_fast(o); int nv=0; for(int i=0;i<no;i++) nv+=gray_check(o[i]);
  int st=0; if(useG) for(int g=0;g<NG;g++) st+=(dg[K][g]==INF); else st=1;
  if(fout&&nv){ for(int i=0;i<no;i++) if(gray_check(o[i])){ uint16_t b[K+2]; for(int t=0;t<K;t++) b[t]=sel[t]; b[K]=o[i]; b[K+1]=st; fwrite(b,2,K+2,fout);} }
  leaves+=wcur; if(nv){ orbits+=wcur*nv; cosets+=wcur*nv*(useG?(double)NG/st:1); stabhist[st]+=wcur*nv; } }
static void dfs(int j){ nodew[j]+=wcur; if(j==K){ leaf(); return; }
  for(int w=0;w<W;w++){ uint64_t m=cnd[j][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int s=w*64+b; if(try_child(j,s)){ dfs(j+1); undo(j);} } } }
static void root(){ memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
  for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1; }
int main(int argc,char**argv){
  // argv: mode t H ...
  T=atoi(argv[2]); H=atoi(argv[3]); char fn[64];
  FILE*f=fopen("qC.bin","rb"); fread(qC,2,NA,f); fclose(f); f=fopen("mC.bin","rb"); fread(mC,2,NA,f); fclose(f);
  sprintf(fn,"cand_%d.bin",T); f=fopen(fn,"rb"); nc=fread(cand,4,4096,f); fclose(f);
  if(nc<1||nc>64*W){fprintf(stderr,"nc %d candidates, limit %d\n",nc,64*W); return 1;}
  sprintf(fn,"gperm_%d.bin",T); f=fopen(fn,"rb"); fseek(f,0,SEEK_END); NG=ftell(f)/(2*nc); rewind(f); if(NG>MAXG){fprintf(stderr,"NG %d > MAXG\n",NG); return 1;} perm=malloc(2*(size_t)NG*nc); fread(perm,2,(size_t)NG*nc,f); fclose(f); dg=malloc(sizeof(*dg)*(K+1)); for(int i=0;i<=K;i++) dg[i]=malloc(2*(size_t)NG); stabhist=calloc((size_t)NG+2,sizeof(double));
  for(int i=0;i<nc;i++){ memset(adj[i],0,sizeof adj[i]); for(int k=0;k<nc;k++){ if(k==i) continue; int a=cand[i],b=cand[k]; int y=add(a,b);
      if(bden(a,b)==0 && mC[y]>=12 && mC[add(y,T)]>=12) adj[i][k>>6]|=1ULL<<(k&63);} }
  fprintf(stderr,"t=%d nc=%d NG=%d\n",T,nc,NG);
  if(!strcmp(argv[1],"known")){ int k[K]; FILE*g=fopen("known.txt","r"); for(int i=0;i<K;i++) fscanf(g,"%d",&k[i]); fclose(g); useG=0; NG=1; root();
    for(int j=0;j<K;j++){ int s=-1; for(int i=0;i<nc;i++) if(cand[i]==k[j]) s=i; int r=(s>=0)&&try_child(j,s); printf("j=%d s=%d ok=%d\n",j,s,r); if(!r) return 0; }
    int o[4096]; int no=cs_fast(o); printf("cs %d, gray %d\n",no,no?gray_check(o[0]):-1); return 0; }
  if(!strcmp(argv[1],"est")){ int D=atoi(argv[4]),trials=atoi(argv[5]); rng+=atoi(argv[6]); useG=atoi(argv[7]); if(!useG) NG=1;
    double tw=0,tw2=0;
    for(int tr=0;tr<trials;tr++){ root(); double w=1; int j=0,dead=0;
      while(j<D){ int ch[1024],nch=0; wcur=w/trials; nodew[j]+=wcur; for(int i=0;i<nc;i++) if(cnd[j][i>>6]>>(i&63)&1){ if(try_child(j,i)){ch[nch++]=i; undo(j);} }
        if(!nch){dead=1;break;} w*=nch; int s=ch[xr()%nch]; try_child(j,s); j++; }
      if(dead) continue; wcur=w/trials; double t1=now(); dfs(D); double dt=(now()-t1)*w; tw+=dt; tw2+=dt*dt; }
    double m=tw/trials, se=sqrt((tw2/trials-m*m)/trials);
    for(int j=0;j<=K;j++) printf("d%d %.2e ",j,nodew[j]); double tt=0; for(int j=1;j<=K;j++) tt+=wt[j];
    printf("\nest orbits %.4e cosets %.4e tests %.3e time %.3e s (se %.2e)\n",orbits,cosets,tt,m,se); return 0; }
  if(!strcmp(argv[1],"full2")){ int r=atoi(argv[4]),R=atoi(argv[5]); sprintf(fn,"reps_%d_%d.bin",T,r); fout=fopen(fn,"wb"); root(); long cnt=0; double t0=now();
    for(int i=0;i<nc;i++){ if(!try_child(0,i)) continue;
      for(int w=0;w<W;w++){ uint64_t m=cnd[1][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int s=w*64+b;
        if(try_child(1,s)){ if(cnt++%R==r) dfs(2); undo(1);} } }
      undo(0); }
    fclose(fout);
    printf("t=%d r=%d R=%d pairs %ld orbits %.0f cosets %.0f leaves %.0f time %.1f\nstab:",T,r,R,cnt,orbits,cosets,leaves,now()-t0);
    for(int s=1;s<=NG;s++) if(stabhist[s]>0) printf(" %d:%.0f",s,stabhist[s]); printf("\n"); return 0; }
  if(!strcmp(argv[1],"full")){ int r=atoi(argv[4]),R=atoi(argv[5]); sprintf(fn,"reps_%d_%d.bin",T,r); fout=fopen(fn,"wb"); root(); int cnt=0; double t0=now();
    for(int i=0;i<nc;i++){ if(try_child(0,i)){ if(cnt++%R==r) dfs(1); undo(0);} }
    fclose(fout); double tt=0; for(int j=1;j<=K;j++) tt+=wt[j];
    printf("t=%d r=%d orbits %.0f cosets %.0f leaves %.0f tests %.0f time %.1f\nstab:",T,r,orbits,cosets,leaves,tt,now()-t0);
    for(int s=1;s<=NG;s++) if(stabhist[s]>0) printf(" %d:%.0f",s,stabhist[s]); printf("\n"); return 0; }
  if(!strcmp(argv[1],"direct")){ int x=atoi(argv[4]); useG=0; NG=1; root(); double t0=now(); if(try_child(0,x)) dfs(1);
    printf("direct first=%d valid %.0f time %.1f\n",x,orbits,now()-t0); return 0; }
  if(!strcmp(argv[1],"expand")){ int x=atoi(argv[4]); long cnt=0,nrep=0; uint16_t b[K];
    for(int a=5;a<argc;a++){ FILE*g=fopen(argv[a],"rb"); while(fread(b,2,K,g)==K){ nrep++; uint16_t seen[256][K]; int ns=0;
        for(int h=0;h<NG;h++){ uint16_t im[K]; for(int i=0;i<K;i++) im[i]=perm[(size_t)h*nc+b[i]];
          for(int i=1;i<K;i++){int y=im[i],k=i-1; while(k>=0&&im[k]>y){im[k+1]=im[k];k--;} im[k+1]=y;}
          if(im[0]!=x) continue; int dup=0; for(int q=0;q<ns&&!dup;q++) if(!memcmp(seen[q],im,2*K)) dup=1; if(!dup) memcpy(seen[ns++],im,2*K); }
        cnt+=ns; } fclose(g); }
    printf("expand first=%d reps %ld images %ld\n",x,nrep,cnt); return 0; }
}
