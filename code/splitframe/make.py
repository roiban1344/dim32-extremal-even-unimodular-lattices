"""Build a research scanner by specializing the pinned walsh8 code."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent.parent / 'walsh8'
s = subprocess.check_output([sys.executable, root/'make.py']).decode()
h = (root/'walsh8.h').read_text()
if (sha256(s.encode()).hexdigest() != '3985e9beced9b4684375bd8ba8aaa583c8a1010e28c14ce669473eb71cd47946'
        or sha256(h.encode()).hexdigest() != '284f1f6241969bf6f407960cc7a5ef699b65e598b739c0b97ceb3eeaaf639e6a'):
    raise SystemExit('review walsh8 changes before regenerating')
if len(sys.argv) > 1:
    glue = Path(sys.argv[1])
    s = subprocess.check_output([sys.executable, glue/'make.py']).decode()
    if (sha256(s.encode()).hexdigest() != '41f8540fe6fe7e1af2c7b393d07922ec6b9fe072ffd538b55560ae5128c9757b'
            or sha256((glue/'shell.h').read_bytes()).hexdigest() != '39af762e9b6aaec2b22241141f6167cf85945257edede01d3c7dd6604fbb7ad6'):
        raise SystemExit('review glueshell changes before regenerating')
s = s[:s.index('static word b[')] + 'static word beta[LINES];\n' + s[s.index('static long tv'):]
s = s[:s.index('static word flip')] + s[s.index('static word swapbits'):]
s = s.replace('n!=LINES || !prepare()', 'n!=LINES || !read_basis()')
h = h.replace('static int setup(void){', '''static int inner;
static int setup(void){
    memset(countrow,0,sizeof countrow);
    memset(begin,0,sizeof begin);
    nextra=0;''')
h = h.replace('unsigned x=beta[i]%B,r=beta[i]%ROWS;', '''unsigned x=beta[i]%B,r=beta[i]%ROWS;
        if(inner && !(x&2048)){keep[i]=0; continue;}''')
h = h.replace('for(int i=0;i<LINES;i+=64){',
              'for(int i=inner ? lineoff[4]&~63u : 0;i<LINES;i+=64){')
h = h.replace('for(unsigned q=0;q<BLOCKS;q++){\n        if(q&pivot)',
              'for(unsigned q=inner?4:0;q<BLOCKS;q++){\n        if(q&pivot)')
h = h.replace('if(!i) tmp[0]=', 'if(!i && !inner) tmp[0]=')
h = h.replace('if(!i) a[0]=', 'if(!i) a[0]=')
# Same frequency accumulation and exception path. The final radix 8
# becomes a radix 4 on the odd input plus two axis lookups and +/-.
tail = h[h.index('static __attribute__((noinline)) int finish('):h.index('__attribute__((noinline)) static int reduced')]
tail = tail.replace('int finish(', 'int merge(unsigned mask,').replace('last8(a+i,v,&bad);',
       'last_split(a+i,v,&bad,mask,i,(prefix>>12&3)*2+high);')
h = h.replace('__attribute__((noinline)) static int reduced', '#include "axes.h"\n'+tail+'\n__attribute__((noinline)) static int reduced')
h = h.replace('int narrow=setup();', '''double t0=now(), axis_time=0, odd_time=0;
    inner=1;
    if(!project() || !setup() || !byteok) return 0;
    index_even();
    double t1=now();
    for(unsigned h=0;h<2048;h++){
        unsigned p=h?1u<<(31-__builtin_clz(h)):0;
        uint64_t neg[4]={0};
        for(unsigned u=0;u<4;u++) for(unsigned l=0;l<64;l++)
            if(!singular((h<<16)|(u<<12)|lane(l))) neg[u]|=UINT64_C(1)<<l;
        if(!(h&1)) build(h);
        if(h<2){
            for(unsigned u=0;u<4;u++){
                word prefix=(h<<16)|(u<<12);
                unsigned n=h?2048:4096;
                for(int j=0;j<2;j++) memset(work[j],0,n*sizeof(vec));
                contribute(prefix,h,p,neg[u],beta,LINES,NULL);
                for(int j=0;j<2;j++) transform(work[j],NULL,j,n);
                if(!collect(n,prefix,p,neg[u],work,topmin)) return 0;
            }
            continue;
        }
        double t=now();
        if(!(h&1)) fold_pair(h,p,neg);
        odd_time+=now()-t;
        unsigned mask=remove_bit(h,p);
        t=now();
        make_axes(h,p,mask,neg);
        axis_time+=now()-t;
        for(unsigned u=0;u<4;u++){
            word prefix=(h<<16)|(u<<12);
            vec *src=folded[h&1][u];
            if(nextra) contribute(prefix,h,p,neg[u],extra,nextra,src);
#ifdef CHECK_AXES
            if(!check_axes(prefix,p,mask,neg[u],src)) return 0;
#endif
            for(int j=0;j<2;j++){
                blocks256(work[0],src+1024,j,1024);
                if(!merge(mask,work[0],prefix,p,j,topmin)) return 0;
            }
        }
    }
    double t2=now();
    inner=0;
    shear_outer();
    if(!project()) return 0;
    int narrow=setup();
    if(getenv("FPV")) fprintf(stderr,"split init %.6f axes %.6f oddfold %.6f inner %.6f\\n",t1-t0,axis_time,odd_time,t2-t1);''')
h = h.replace('for(unsigned h=0;h<B;h++){','for(unsigned h=2048;h<B;h++){')
h = h.replace('long f1=0,f2=0,f3=0;', '''if(getenv("FPV")) fprintf(stderr,"outer %.6f\\n",now()-t2);
    long f1=0,f2=0,f3=0;''')
print(s.replace('#include "walsh8.h"', h))
