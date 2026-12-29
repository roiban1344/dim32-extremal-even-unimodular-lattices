/* descent-driver copy: binary I/O (stdin: int32 n, n*n int8; stdout: n int32 colours). */
/* first-leaf colour refinement on signed min-vector Gram A (int8, n x n). stdin: n then A. prints order + timing */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int n; static int8_t *A; static uint64_t R[9][4096];
static int *nbr,*nbs; static int8_t *nbv;
typedef struct{uint64_t h;int v;} P;
static int cmpP(const void*a,const void*b){const P*x=a,*y=b; return x->h<y->h?-1:x->h>y->h?1:(x->v-y->v);}
static uint64_t mix(uint64_t x){x^=x>>33;x*=0xff51afd7ed558ccdULL;x^=x>>33;x*=0xc4ceb9fe1a85ec53ULL;x^=x>>33;return x;}
/* one refinement to fixpoint; col values 0..ncl-1 canonical */
static int refine(int *col){
  int ncl=0; for(int i=0;i<n;i++) if(col[i]+1>ncl) ncl=col[i]+1;
  P *p=malloc(sizeof(P)*n); uint64_t *h=malloc(8*n);
  for(;;){
    for(int v=0;v<n;v++){ uint64_t s=mix(col[v]+1);
      for(int j=nbs[v];j<nbs[v+1];j++) s+=R[nbv[j]+4][col[nbr[j]]&4095];
      p[v].h=mix(s)^((uint64_t)col[v]<<52); p[v].v=v; }
    /* new colour = rank of (old colour, hash) ; old colour in top bits keeps refinement monotone */
    for(int v=0;v<n;v++) p[v].h=((uint64_t)col[v]<<40)|(p[v].h&((1ULL<<40)-1));
    qsort(p,n,sizeof(P),cmpP);
    int c=0; for(int i=0;i<n;i++){ if(i&&p[i].h!=p[i-1].h) c++; col[p[i].v]=c; }
    c++; if(c==ncl){free(p);free(h);return c;} ncl=c;
  }
}
int main(int argc,char**argv){
  if(fread(&n,4,1,stdin)!=1) return 1; A=malloc((size_t)n*n); if(fread(A,1,(size_t)n*n,stdin)!=(size_t)n*n) return 1;
  uint64_t s=12345; for(int a=0;a<9;a++)for(int c=0;c<4096;c++){s=mix(s+0x9e37);R[a][c]=s;}
  nbs=malloc(4*(n+1)); int m=0; for(long i=0;i<(long)n*n;i++) if(A[i]&&A[i]!=4) m++;
  nbr=malloc(4*m); nbv=malloc(m); m=0;
  for(int v=0;v<n;v++){ nbs[v]=m; for(int w=0;w<n;w++){int a=A[(long)v*n+w]; if(a&&w!=v){nbr[m]=w;nbv[m]=a;m++;}} } nbs[n]=m;
  int *col=calloc(n,4); double t0=now(); int reps=1,depth=0,ncl=0;
  for(int r=0;r<reps;r++){
    memset(col,0,4*n); ncl=refine(col); depth=0;
    while(ncl<n){ /* smallest non-singleton cell, smallest colour */
      int *sz=calloc(ncl,4); for(int i=0;i<n;i++) sz[col[i]]++;
      int bc=-1; for(int c=0;c<ncl;c++) if(sz[c]>1&&(bc<0||sz[c]<sz[bc])) bc=c;
      int v=0, want=0, seen=0; for(v=0;v<n;v++) if(col[v]==bc){ if(seen==want) break; seen++; } if(v==n){ fprintf(stderr,"nochoice\n"); return 2; }
      for(int i=0;i<n;i++) col[i]*=2; col[v]-=1;  /* v first in its cell */
      for(int i=0;i<n;i++) col[i]+=1; free(sz);
      ncl=refine(col); depth++;
    }
  }
  double t=(now()-t0)/reps;
  (void)t; fwrite(col,4,n,stdout);
  return 0;
}
