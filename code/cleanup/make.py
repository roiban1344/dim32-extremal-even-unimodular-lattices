"""Generate t1check.c: the #46 pair scanner (q060/fp2color.c) with the #78 blocked enumeration (walsh8/centres.h,
map.h) and an early stop after the first prefix whose finished counts hold a class with >= TOPMIN (66) pairs,
i.e. a frame of >= 12 lines. Output on a stop: {"extremal":true,"t1":1,"class":x,"m":m,"done":prefixes,...}.
Without a stop the full #46 output follows with "t1":0 (no k>=12 frame: the lattice is a cleanup candidate).
Usage: python3 make.py > t1check.c && gcc -O3 -march=native -I../walsh8 -o t1check t1check.c -lm"""
from pathlib import Path
from hashlib import sha256

src = (Path(__file__).resolve().parent.parent / "q060/fp2color.c").read_bytes()
if sha256(src).hexdigest() != "a370d2155efa5366f4a485638f0ecac760984a0487d1d761f2c93781851e6ca5":
    raise SystemExit("review #46 before regenerating")
s = src.decode()
s = s[s.index("#if !defined(__AVX512"):]
s = s.replace('#include "../enum-trivial/fp32v3.c"', '#error "Requires AVX-512BW and VPOPCNTDQ"', 1)
s = s.replace("#undef main", '#undef main\n#include "centres.h"\n#include "map.h"', 1)

def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)

sub("long nodes=enumerate(4.0);", "long nodes=blocked_enum(4.0);")
sub("if(sel && unselect())", "if(sel && map_back())")
sub("      scan(p,size,r,topmin);\n", """      scan(p,size,r,topmin);
      done++;
      /* a finished prefix with a class of exactly 66 or 78 pairs (a frame of 12 or 13 lines, the frames the descent
         builds from, drive.M_OF): the lattice is in reach of the descent. Classes of >= 91 pairs do not stop. */
      for(;seen<ntop;seen++) if((top[seen].m==66 || top[seen].m==78) && !getenv("T1FULL")){
        printf("{\\"extremal\\":true,\\"t1\\":1,\\"class\\":%u,\\"m\\":%d,\\"done\\":%d,\\"t_enum\\":%.4f,\\"t_xor\\":%.4f}\\n",
               top[seen].id,top[seen].m,done,t1-t0,now()-t1);
        return 0;
      }
""")
sub("  unsigned special=", "  int done=0; size_t seen=0;\n  unsigned special=")
sub('printf("{\\"extremal\\":true,\\"lines\\"', 'printf("{\\"extremal\\":true,\\"t1\\":%d,\\"done\\":%d,\\"lines\\"')
sub('[",n,nodes,t1-t0,t2-t1,pairs_even);', '[",t12,done,n,nodes,t1-t0,t2-t1,pairs_even);')
sub("  long pairs_even=", "  int t12=0; for(size_t q=0;q<ntop;q++) t12|=top[q].m==66 || top[q].m==78;\n  long pairs_even=")
print(s)
