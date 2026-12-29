"""Use the sparse correction for each possible leading pivot of #88."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent.parent/'walsh8'
s = subprocess.check_output([sys.executable, root/'make.py']).decode()
h = (root/'walsh8.h').read_text()
if (sha256(s.encode()).hexdigest() != '3985e9beced9b4684375bd8ba8aaa583c8a1010e28c14ce669473eb71cd47946'
        or sha256(h.encode()).hexdigest() != '284f1f6241969bf6f407960cc7a5ef699b65e598b739c0b97ceb3eeaaf639e6a'):
    raise SystemExit('review walsh8 changes first')
h = h.replace('static int setup(void){','''static int nterms;
static int setup(void){
    nextra=0;
    memset(countrow,0,sizeof countrow);
    memset(begin,0,sizeof begin);''')
h = h.replace('if(++used[x]>max)', 'if(!(x&2048)){keep[i]=0;continue;}\n        if(++used[x]>max)')
h = h.replace('    byteok=max<=63;', '    nterms=total; byteok=max<=63;')
h = h.replace('i<LINES;i+=64)', 'i<nterms;i+=64)').replace('i<LINES;i+=16)', 'i<nterms;i+=16)')
h = h.replace('folded[2][4][B/2]', 'folded[2][4][B/2+13]')
h = h.replace('if(!i) tmp[0]=ADD(tmp[0],_mm512_set1_epi16(288));',
              '''for(int j=0;j<16;j++) tmp[j]=ADD(tmp[j],tmp[j]);
                if(!i) tmp[0]=ADD(tmp[0],_mm512_set1_epi16(2304));''')
h = h[:h.index('static inline vec combine(')] + h[h.index('#define ADD '):]
h = h[:h.index('static __attribute__((noinline)) int finish(')] + '''#define ALL_PIVOTS
#include "residual.h"
#include "pivots.h"
static int reduced(int topmin,double *gen,double *sc){
    (void)sc;
    double t=now();
    if(!all_pivots(topmin)) return 0;
    *gen=now()-t;
''' + h[h.index('    long f1=0,'):]
print(s.replace('#include "walsh8.h"', h))
