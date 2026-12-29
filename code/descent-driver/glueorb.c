// Orderly generation of O(C)-orbits of glue cosets (13-sets of canonical reps in A_C), modulo W(B13).
// usage: ./orbit MODE args ; MODE: est D trials seed useG   (random path to depth D, then exhaustive subtree)
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>
#define NA 32768
#define K 13
#define T (4<<12)
#define INF 0xFFFF
static int8_t qC[NA]; static int16_t mC[NA]; static int32_t *chk; static int nchk;
#define MAXG (1<<20)   /* eqm[] in try_child is MAXG/32 masks on the stack (128 KB per level) */
static int nc, cand[4096], NG=256, useG=1; static uint16_t *perm; static uint16_t *permT; // perm[g*nc+i], permT[i*256+g]
#define W 32
static uint64_t adj[4096][W];
static inline int add(int x,int y){ return ((((x>>12)+(y>>12))&7)<<12) | ((x^y)&0xFFF); }
static inline int neg(int x){ return (((8-(x>>12))&7)<<12) | (x&0xFFF); }
static inline int mul(int k,int x){ int r=0; if(k<0){k=-k;x=neg(x);} for(int i=0;i<k;i++) r=add(r,x); return r; }
static inline int bden(int x,int y){ int v=((qC[add(x,y)]-qC[x]-qC[y])%16+16)%16; return (v/2)%8; }
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rng=88172645463325252ULL; static inline uint64_t xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
// state
static int sel[K+1], val[K+1];
static uint64_t cnd[K+1][W];
static uint16_t **dg;
static int sums[7][4000]; static int nsum[7];
static double wcur=1; static double nodew[K+2];
static long nodes[K+2], tests[K+2], rejC[K+2], rejV[K+2], rejL[K+2];
static double leaves=0, orbits=0, cosets=0, *stabhist;
static int cs_opts(int*out){ int S=0; for(int i=0;i<K;i++) S=add(S,val[i]); int n=0;
  for(int x=0;x<NA;x++){ if(add(x,x)!=S||qC[x]!=3) continue; int g=1; for(int i=0;i<K&&g;i++) if(bden(x,val[i])!=6) g=0; if(g) out[n++]=x; } return n; }
static int full_check(int cs){ for(int t=0;t<nchk;t++){ int32_t*a=chk+15*(size_t)t; if(!a[13]) continue; int x=cs;
    for(int i=0;i<K;i++) if(a[i]) x=add(x,mul(a[i],val[i])); if(a[14]+mC[x]<32) return 0; } return 1; }
// try child s at depth j (j chosen so far). returns 1 if accepted (state for depth j+1 filled)
static int savelen[K+1][7];
static double wt[K+2];
static int CORE=0; static int CHECKFULL=0; static FILE*fout=0;
static int try_child(int j,int s){
  tests[j+1]++; wt[j+1]+=wcur;
  // canonicity
  if(useG){
    uint16_t *d=dg[j], *nd=dg[j+1];
    if(NG%32==0){ int NV=NG/32;
      __m512i S=_mm512_set1_epi16(s), I=_mm512_set1_epi16(-1); __mmask32 eqany=0; __mmask32 eqm[MAXG/32];
      for(int v=0;v<NV;v++){ __m512i gs=_mm512_loadu_si512(permT+(size_t)s*NG+32*v), dv=_mm512_loadu_si512(d+32*v);
        __m512i eff=_mm512_min_epu16(dv,S);
        if(_mm512_cmplt_epu16_mask(gs,eff)){ rejC[j+1]++; return 0; }
        __mmask32 isinf=_mm512_cmpeq_epi16_mask(dv,I);
        __mmask32 gseq=_mm512_cmpeq_epi16_mask(gs,S);
        __m512i ndv=_mm512_mask_blend_epi16(isinf, dv, _mm512_mask_blend_epi16(gseq,S,I));
        _mm512_storeu_si512(nd+32*v,ndv);
        eqm[v]=_mm512_cmpeq_epi16_mask(gs,dv)&~isinf; eqany|=eqm[v]; }
      if(eqany) for(int v=0;v<NV;v++){ __mmask32 m=eqm[v]; while(m){ int g=32*v+__builtin_ctz(m); m&=m-1; uint16_t gs=perm[(size_t)g*nc+s];
        int A[K+1],B[K+1],n=j+1; for(int i=0;i<j;i++){A[i]=sel[i];B[i]=perm[(size_t)g*nc+sel[i]];} A[j]=s; B[j]=gs;
        for(int i=1;i<n;i++){int x=B[i],k=i-1; while(k>=0&&B[k]>x){B[k+1]=B[k];k--;} B[k+1]=x;}
        int r=INF; for(int i=0;i<n;i++) if(A[i]!=B[i]){ if(B[i]<A[i]){rejC[j+1]++;return 0;} r=A[i]; break; }
        nd[g]=r; } }
    } else
    for(int g=0;g<NG;g++){ uint16_t gs=perm[(size_t)g*nc+s];
      if(d[g]==INF){ if(gs<s){ rejC[j+1]++; return 0; } nd[g]=(gs==s?INF:s); continue; }
      if(gs<d[g]){ rejC[j+1]++; return 0; }
      if(gs==d[g]){ // recompute
        int A[K+1],B[K+1],n=j+1; for(int i=0;i<j;i++){A[i]=sel[i];B[i]=perm[(size_t)g*nc+sel[i]];} A[j]=s; B[j]=gs;
        for(int i=1;i<n;i++){int x=B[i],k=i-1; while(k>=0&&B[k]>x){B[k+1]=B[k];k--;} B[k+1]=x;} // A sorted already
        int r=INF; for(int i=0;i<n;i++) if(A[i]!=B[i]){ if(B[i]<A[i]){rejC[j+1]++;return 0;} r=A[i]; break; }
        nd[g]=r;
      } else nd[g]=d[g];
    }
  }
  // validity: subset sums
  int x=cand[s];
  for(int k=0;k<=6;k++) savelen[j][k]=nsum[k];
  for(int k=(j<6?j:6);k>=0;k--){ int need=32-4*(k+1); int n=savelen[j][k];
    for(int i=0;i<n;i++){ int y=add(sums[k][i],x);
      if(k>=2 && (mC[y]<need || mC[add(y,T)]<need)){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; rejV[j+1]++; return 0; }
      if(k+1<=6) sums[k+1][nsum[k+1]++]=y; }
  }
  // lookahead
  int pc=0; for(int w=0;w<W;w++){ uint64_t m=cnd[j][w]&adj[s][w]; int b=w*64; uint64_t gt= (b+63<=s)?0: (b>s?~0ULL: (~0ULL<<(s-b+1)) ); m&=gt; cnd[j+1][w]=m; pc+=__builtin_popcountll(m); }
  if(pc<K-(j+1)){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; rejL[j+1]++; return 0; }
  if(CORE && K-(j+1)>=2){ int need=K-(j+1)-1; int changed=1;
    while(changed){ changed=0; pc=0;
      for(int w=0;w<W;w++){ uint64_t m=cnd[j+1][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int c=w*64+b; int dgc=0;
          for(int u=0;u<W && dgc<need;u++) dgc+=__builtin_popcountll(adj[c][u]&cnd[j+1][u]);
          if(dgc<need){ cnd[j+1][w]&=~(1ULL<<b); changed=1; } else pc++; } } 
      if(pc<K-(j+1)) break; }
    if(pc<K-(j+1)){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; rejL[j+1]++; return 0; } }
  sel[j]=s; val[j]=x; nodes[j+1]++;
  return 1;
}
static void undo(int j){ for(int q=0;q<=6;q++) nsum[q]=savelen[j][q]; }
static int cs_fast(int*out){ int S=0; for(int i=0;i<K;i++) S=add(S,val[i]); if(S&0xFFF) return 0; int a=(S>>12); if(a&1) return 0; a>>=1; int n=0;
  for(int h=0;h<2;h++) for(int u=0;u<4096;u++){ int x=(((a+4*h)&7)<<12)|u; if(qC[x]!=3) continue; int g=1; for(int i=0;i<K&&g;i++) if(bden(x,val[i])!=6) g=0; if(g) out[n++]=x; } return n; }
static int gray_check(int cs){ // classes cs - sum_{i in N} c_i (and +t) for all N subset of [13]: norm (13+8|N|)/8 ... use mR from chk is not needed: min over reps.
  int x=cs; int in[K]={0};
  for(int m=0;m<(1<<K);m++){
    if(m){ int i=__builtin_ctz(m); if(in[i]){ x=add(x,val[i]); in[i]=0;} else { x=add(x,neg(val[i])); in[i]=1; } }
    int sz=__builtin_popcount(m^(m>>1)); int need; // class cs - sum_N c_i : rep (1/4)sum(+-e) with |N| entries -> min norm 13/8 for both? 
    (void)sz; need=32-13; if(mC[x]<need||mC[add(x,T)]<32-21) return 0; }
  return 1; }
static void leaf(){ int o[64]; int no=cs_fast(o); int nv=0; for(int i=0;i<no;i++){ int gc=gray_check(o[i]); nv+=gc; if(CHECKFULL && gc!=full_check(o[i])) {fprintf(stderr,"MISMATCH\n"); exit(1);} }
  int st=0; if(useG) for(int g=0;g<NG;g++) st+=(dg[K][g]==INF); else st=1;
  if(fout&&nv){ for(int i=0;i<no;i++) if(gray_check(o[i])){ uint16_t b[K+2]; for(int t=0;t<K;t++) b[t]=sel[t]; b[K]=o[i]; b[K+1]=st; fwrite(b,2,K+2,fout);} }
  leaves+=wcur; if(nv){ orbits+=wcur*nv; cosets+=wcur*nv*(useG?(double)NG/st:1); stabhist[st]+=wcur; } }
static void dfs(int j){
  nodew[j]+=wcur;
  if(j==K){ leaf(); return; }
  for(int w=0;w<W;w++){ uint64_t m=cnd[j][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int s=w*64+b;
      if(try_child(j,s)){ dfs(j+1); undo(j);} } }
}
int main(int argc,char**argv){
  FILE*f=fopen("qC.bin","rb"); fread(qC,1,NA,f); fclose(f); f=fopen("mC.bin","rb"); fread(mC,2,NA,f); fclose(f);
  f=fopen("chk.bin","rb"); fseek(f,0,SEEK_END); long sz=ftell(f); rewind(f); chk=malloc(sz); fread(chk,1,sz,f); fclose(f); nchk=sz/60;
  f=fopen("cand.bin","rb"); nc=fread(cand,4,4096,f); fclose(f);
  if(nc<1||nc>64*W){fprintf(stderr,"nc %d candidates, limit %d\n",nc,64*W); return 1;}
  f=fopen("gperm.bin","rb"); fseek(f,0,SEEK_END); NG=ftell(f)/(2*nc); rewind(f); if(NG>MAXG){fprintf(stderr,"NG %d > MAXG\n",NG); return 1;}
  perm=malloc(2*(size_t)NG*nc); fread(perm,2,(size_t)NG*nc,f); fclose(f); permT=malloc(2*(size_t)NG*nc); for(int g=0;g<NG;g++) for(int i=0;i<nc;i++) permT[(size_t)i*NG+g]=perm[(size_t)g*nc+i];
  dg=malloc(sizeof(*dg)*(K+1)); for(int i=0;i<=K;i++) dg[i]=malloc(2*(size_t)NG+64); stabhist=calloc((size_t)NG+2,sizeof(double));
  for(int i=0;i<nc;i++){ memset(adj[i],0,sizeof adj[i]); for(int k=0;k<nc;k++){ if(k==i) continue; int a=cand[i],b=cand[k]; int y=add(a,b);
      if(bden(a,b)==0 && mC[y]>=24 && mC[add(y,T)]>=24) adj[i][k>>6]|=1ULL<<(k&63);} }
  if(!strcmp(argv[1],"known")){ int k[14]; FILE*g=fopen("known_sorted.txt","r"); for(int i=0;i<14;i++) fscanf(g,"%d",&k[i]); fclose(g);
    useG=atoi(argv[2]); if(!useG) NG=1;
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1;
    for(int j=0;j<K;j++){ int s=-1; for(int i=0;i<nc;i++) if(cand[i]==k[j]) s=i; int inc=(cnd[j][s>>6]>>(s&63))&1;
      int r=try_child(j,s); if(j==K-1&&r){ int o[64],o2[64]; int n1=cs_opts(o), n2=cs_fast(o2); printf("cs %d %d | %d %d | full %d gray %d\n",n1,n2,n1?o[0]:-1,n2?o2[0]:-1, n1?full_check(o[0]):-1, n1?gray_check(o[0]):-1);} printf("j=%d s=%d incand=%d ok=%d C%ld V%ld L%ld\n",j,s,inc,r,rejC[j+1],rejV[j+1],rejL[j+1]); if(!r) break; }
    return 0; }
  if(!strcmp(argv[1],"direct")){ int x=atoi(argv[2]); useG=0; NG=1;
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    dg[0][0]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1; wcur=1; double t0=now();
    if(try_child(0,x)) dfs(1);
    printf("direct first=%d valid sets %.0f leaves %.0f time %.1f\n",x,orbits,leaves,now()-t0); return 0; }
  if(!strcmp(argv[1],"expand")){ int x=atoi(argv[2]); long cnt=0, nrep=0; uint16_t b[K];
    for(int r=3;r<argc;r++){ FILE*g=fopen(argv[r],"rb"); while(fread(b,2,K,g)==K){ nrep++;
        // distinct images with min == x
        uint16_t seen[256][K]; int ns=0;
        for(int h=0;h<256;h++){ uint16_t im[K]; for(int i=0;i<K;i++) im[i]=perm[h*nc+b[i]];
          for(int i=1;i<K;i++){int y=im[i],k=i-1; while(k>=0&&im[k]>y){im[k+1]=im[k];k--;} im[k+1]=y;}
          if(im[0]!=x) continue; int dup=0; for(int q=0;q<ns&&!dup;q++) if(!memcmp(seen[q],im,2*K)) dup=1; if(!dup){ memcpy(seen[ns++],im,2*K);} }
        cnt+=ns; } fclose(g); }
    printf("expand first=%d reps %ld images-with-min %ld\n",x,nrep,cnt); return 0; }
  if(!strcmp(argv[1],"first")){ int f0=atoi(argv[2]); char fn[64]; sprintf(fn,"first_%d.bin",f0); fout=fopen(fn,"wb");
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1; wcur=1; double t0=now();
    if(try_child(0,f0)){ dfs(1); undo(0);} fclose(fout);
    printf("first=%d orbits %.0f leaves %.0f time %.1f rejC %ld rejV %ld rejL %ld nodes1 %ld\n",f0,orbits,leaves,now()-t0,rejC[1],rejV[1],rejL[1],nodes[1]); return 0; }
  if(!strcmp(argv[1],"full2")){ int r=atoi(argv[2]),R=atoi(argv[3]); char fn[64]; sprintf(fn,"reps_%d.bin",r); fout=fopen(fn,"wb");
    // slices by the first TWO elements (the first element alone gives only |cand|/|G|-ish roots: bad balance)
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1;
    long cnt=0; double t0=now(); wcur=1;
    for(int i=0;i<nc;i++){ if(!try_child(0,i)) continue;
      for(int w=0;w<W;w++){ uint64_t m=cnd[1][w]; while(m){ int b=__builtin_ctzll(m); m&=m-1; int s=w*64+b;
        if(try_child(1,s)){ if(cnt++%R==r) dfs(2); undo(1);} } }
      undo(0); }
    fclose(fout);
    printf("r=%d R=%d pairs %ld leaves %.0f orbits %.0f cosets %.0f time %.1f\n",r,R,cnt,leaves,orbits,cosets,now()-t0);
    printf("stab hist:"); for(int s=1;s<=NG;s++) if(stabhist[s]>0) printf(" %d:%.0f",s,stabhist[s]); printf("\n"); return 0; }
  if(!strcmp(argv[1],"full")){ int r=atoi(argv[2]),R=atoi(argv[3]); char fn[64]; sprintf(fn,"reps_%d.bin",r); fout=fopen(fn,"wb");
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1;
    int cnt=0; double t0=now(); wcur=1;
    for(int i=0;i<nc;i++){ if(try_child(0,i)){ if(cnt++%R==r){ double l0=orbits; dfs(1); fprintf(stderr,"r%d first=%d orbits %.0f  t=%.0f\n",r,i,orbits-l0,now()-t0);} undo(0);} }
    fclose(fout);
    printf("r=%d leaves %.0f orbits %.0f cosets %.0f time %.1f\n",r,leaves,orbits,cosets,now()-t0);
    printf("stab hist:"); for(int s=1;s<=NG;s++) if(stabhist[s]>0) printf(" %d:%.0f",s,stabhist[s]); printf("\n");
    printf("nodes:"); for(int j=0;j<=K;j++) printf(" %.0f",nodew[j]); printf("\ntests:"); for(int j=1;j<=K;j++) printf(" %.0f",wt[j]); printf("\n"); return 0; }
  int D=atoi(argv[2]); int trials=atoi(argv[3]); rng+=atoi(argv[4]); useG=atoi(argv[5]); if(!useG) NG=1; CORE=argc>6?atoi(argv[6]):0;
  double t0=now(); double tw=0; double tw2=0;
  for(int tr=0;tr<trials;tr++){
    // root
    memset(cnd[0],0,sizeof cnd[0]); for(int i=0;i<nc;i++) cnd[0][i>>6]|=1ULL<<(i&63);
    for(int g=0;g<NG;g++) dg[0][g]=INF; for(int q=0;q<=6;q++) nsum[q]=0; sums[0][0]=0; nsum[0]=1;
    double w=1; int j=0, dead=0;
    while(j<D){
      int ch[4096], nch=0; wcur=w/trials; nodew[j]+=wcur;
      for(int i=0;i<nc;i++) if(cnd[j][i>>6]>>(i&63)&1){ if(try_child(j,i)){ ch[nch++]=i; undo(j);} }
      if(!nch){dead=1;break;}
      w*=nch; int s=ch[xr()%nch]; try_child(j,s); j++;
    }
    if(dead) continue;
    wcur=w/trials; double t1=now(); dfs(D); double dt=(now()-t1)*w; tw+=dt; tw2+=dt*dt;
    for(int q=j-1;q>=0;q--) undo(q);
  }
  double m=tw/trials, se=sqrt((tw2/trials-m*m)/trials);
  printf("useG=%d D=%d trials=%d wall %.1fs\n",useG,D,trials,now()-t0);
  for(int j=0;j<=K;j++) printf("d%d %.3e  ",j,nodew[j]); printf("\n");
  printf("est leaves %.4e  orbits(valid) %.4e  cosets(valid) %.4e  est total time %.3e s (se %.2e)\n",leaves,orbits,cosets,m,se);
  { double tt=0; for(int j=1;j<=K;j++) tt+=wt[j]; printf("total tests %.3e\n",tt);}
  printf("tests:"); for(int j=1;j<=K;j++) printf(" %.2e",wt[j]); printf("\n");
  printf("stab hist:"); for(int s=1;s<=NG;s++) if(stabhist[s]>0) printf(" %d:%.3e",s,stabhist[s]); printf("\n");
}
