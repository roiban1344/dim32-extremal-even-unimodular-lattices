"""Specialize the pinned #106 scanners. Run inside a scratch directory."""
from hashlib import sha256
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
odd = Path(sys.argv[1])
hashes = {
    "old.c": "3985e9beced9b4684375bd8ba8aaa583c8a1010e28c14ce669473eb71cd47946",
    "walsh8.h": "284f1f6241969bf6f407960cc7a5ef699b65e598b739c0b97ceb3eeaaf639e6a",
    "axes.h": "c528d580e233b47dec1bbf71ad04552e35a53ff42ef27997541d6f00db8d8e3a",
    "split.c": "dba5ec3b236842e86fdf9bea81bbc27b49d07f7a3e7b25cb09ce10ae229fc03e",
    "joint.c": "47040659d95750a516c796bb7f3353de78a36ae4cd56563227ff5e2ce3eb5c19",
    "plain.c": "2c1d3204a23e632284a6536d15a52547ade7889c8babd7ce045c15f0ba41a325",
    "odd.c": "c9fb11b4af561b3ed118f704797d95e0eaf82d6609296b3eadc6bd9e7a25d7bc",
    "jointodd.c": "8275aa739011e40dc2d9fa2d5db6603ce7e4f7794aa87b25b7a88faffe38fa24",
    "residual.h": "d1b487034b939b2624cd145feebed31c2413edcc5a54db1c252568e6ec50a241",
    "pivots.h": "a057904465f2c4001070e04af9f298628187942cf6526fc5b66d5935815b6097",
}


def read(path):
    data = path.read_bytes()
    if sha256(data).hexdigest() != hashes[path.name]:
        raise ValueError(f"review #106 changes to {path}")
    return data.decode()


def shrink(s, name):
    pos = s.index("int "+name+"(")
    a = s.index("vec tally[4]", pos)
    b = s.index("for(unsigned i=0;i<256;i++){", a)
    c = s.index("vec x=_mm512_add_epi8(_mm512_shuffle_epi8", b)
    d = s.index("flush_bins(tally,sum);", c)
    e = s.index("for(int j=1;j<=7;j++) freq", d)
    init = "vec tally[2]={0},sum[4]={0},bad=_mm512_setzero_si512();\n    "
    if name == "count_odd":
        init += "vec small=bad, visible=bad;\n    "
        body = s[b:c].rstrip()+"\n        }"
    else:
        body = s[b:s.rindex("for(int j=0;j<4;j++){", b, c)].rstrip()
    return (s[:a]+init+body+"\n        vote4(tally,v);\n        if(i%3==2 || i==255) drain4(tally,sum);"
            +s[s.index(";",d)+1:e]+"finish4(sum);"+s[s.index(";",s.index("freq",e))+1:])


s = read(Path(sys.argv[2]))
if '#include "walsh8.h"' in s:
    s = s.replace('#include "walsh8.h"', read(here.parent/"walsh8/walsh8.h"))
if '#include "residual.h"' in s:
    h = shrink(read(odd/"residual.h"), "count_odd")
    read(odd/"pivots.h")
    s = s.replace('#include "residual.h"', h)
else:
    s = shrink(s, "finish")
s = s.replace('#define ADD ', '#include "hist.h"\n#define ADD ')
if "int merge(" in s:
    read(here.parent/"splitframe/axes.h")
    s = shrink(s, "merge")
s = s.replace('long f1=0,f2=0,f3=0;', 'if(!restore()) return 0;\n    long f1=0,f2=0,f3=0;')
if "int merge(" in s:
    start = s.index("static __attribute__((noinline)) int merge(")
    s = s[:start]+'#ifdef PAIR_LUT\n#include "pair.h"\n#endif\n'+s[start:]
    a = s.index('        vec v[4];', start)
    b = s.index('        if(i%3==2', a)
    s = s[:a]+'''#ifdef PAIR_LUT
        if(paired(a+i,tally,&bad,mask,i,(prefix>>12&3)*2+high)) pending[num++]=i;
#else
'''+s[a:b]+'#endif\n'+s[b:]
    s = s.replace("    inner=1;", "#ifdef PAIR_LUT\n    setup_pairs();\n#endif\n    inner=1;")
if "int count_odd(" not in s:
    print(s)
    sys.exit(0)
pos = s.index("static __attribute__((noinline)) int count_odd(")
s = s[:pos]+'''#ifdef PROBE
#include "probe.h"
#endif
'''+s[pos:]
pos = s.index("        last8(a+i,v,&bad);", pos)
s = s[:pos]+'''#ifdef PROBE
        probe(a+i);
#endif
'''+s[pos:]
s = s.replace('    if(!restore())', '''#ifdef PROBE
    report_bounds();
#endif
    if(!restore())''')
print(s)
