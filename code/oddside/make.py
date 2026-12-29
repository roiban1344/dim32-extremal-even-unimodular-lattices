"""Specialize the outer half of the pinned splitframe scanner."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

base = Path(sys.argv[1])
s = subprocess.check_output([sys.executable, base/'make.py', *sys.argv[2:]]).decode()
hashes = {'dba5ec3b236842e86fdf9bea81bbc27b49d07f7a3e7b25cb09ce10ae229fc03e',
          '47040659d95750a516c796bb7f3353de78a36ae4cd56563227ff5e2ce3eb5c19'}
if (sha256(s.encode()).hexdigest() not in hashes or
        sha256((base/'axes.h').read_bytes()).hexdigest() != 'c528d580e233b47dec1bbf71ad04552e35a53ff42ef27997541d6f00db8d8e3a'):
    raise SystemExit('review splitframe changes first')
# setup and the packed lookup now handle only odd terms, also on the outside.
s = s.replace('inner && !(x&2048)', '!(x&2048)')
# Both halves use only the odd rows. Avoid stale / unused index work.
s = s.replace('static int inner;', 'static int inner, nterms;')
s = s.replace('    byteok=max<=63;', '    nterms=(int)total; byteok=max<=63;')
s = s.replace('i<LINES;i+=64)', 'i<nterms;i+=64)').replace('i<LINES;i+=16)', 'i<nterms;i+=16)')
s = s.replace('inner ? lineoff[4]&~63u : 0', '0')
s = s.replace('folded[2][4][B/2]', 'folded[2][4][B/2+13]')
s = s.replace('if(!i && !inner) tmp[0]=ADD(tmp[0],_mm512_set1_epi16(288));',
              '''if(!inner){
                    for(int j=0;j<16;j++) tmp[j]=ADD(tmp[j],tmp[j]);
                    if(!i) tmp[0]=ADD(tmp[0],_mm512_set1_epi16(2304));
                }''')
s = s[:s.index('static __attribute__((noinline)) int finish(')] + s[s.index('#include "axes.h"'):]
s = s.replace('#include "axes.h"', '#include "axes.h"\n#include "residual.h"')
s = s[:s.index('    int narrow=setup();')] + '''    (void)gen;
    (void)sc;
    if(!setup() || !byteok || !outside(topmin)) return 0;
    if(getenv("FPV")) fprintf(stderr,"split init %.6f axes %.6f oddfold %.6f inner %.6f\\n",t1-t0,axis_time,odd_time,t2-t1);
''' + s[s.index('    if(getenv("FPV")) fprintf(stderr,"outer '):]
s = s.replace('  if(getenv("FPV")) fprintf(stderr,"gen+count %.4f scan %.4f\\n",tgen,tsc);','')
print(s)
