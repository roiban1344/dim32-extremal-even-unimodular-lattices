"""Q004: generate probe.c from the stand-alone #106 scanner (oddside/plain.py): stop at the first class of exactly
66 or 78 pairs (a 12- or 13-line frame, the frames the descent builds from, drive.M_OF) and print its number of pairs m, then 12 of its
norm-8 lines in the input basis (witness.h). Exit 2 otherwise (no such class, or no witness): the caller scans in full.
From Codex PR #188 (cleanup32/make.py); changed here: the stop was m >= 66, which also stops at frames of >= 14 lines
that the descent does not build from.
Usage: python3 make.py ../../local/x/plain.c > probe.c  (see build.sh)"""
from hashlib import sha256
from pathlib import Path
import sys

src = Path(sys.argv[1]).read_bytes()
if sha256(src).hexdigest() != '2c1d3204a23e632284a6536d15a52547ade7889c8babd7ce045c15f0ba41a325':
    raise SystemExit('review oddside/plain.py first')
s = src.decode()
s = s.replace('static int prepare(void){', '''static word masks[LINES];
static int prepare(void){''').replace('y[v]=flip(a);', 'masks[v]=x; y[v]=flip(a);')
print(s[:s.index('  if(ntop==capacity)')].replace('static void record(', '#include "witness.h"\nstatic void record('))
print('  if(m==66 || m==78){ witness_m=m; witness(x); }\n}')
print(s[s.index('/* Direct spectrum'):s.index('int main(int argc')])
print('''
int main(void){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++)
        if(scanf("%ld",&G[i][j])!=1) return 1;
    double start=now();
    select_basis(10);
    blocked_enum(4.0);
    if(nX!=LINES) return 2;
#ifdef RESTORE
    if(map_back()) return 2;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) UB[i][j]=(i==j);
#endif
    if(!prepare()) return 2;
    if(getenv("PROFILE")) fprintf(stderr,"%.6f",now()-start);
    all_pivots(66);
    return 2; /* 要全走査。陰性とは限らない */
}
#endif''')
