"""Generate the Walsh scanner with batched enumeration and #46-compatible I/O."""
from pathlib import Path
from hashlib import sha256

src = (Path(__file__).resolve().parent.parent / "q060/fp2color.c").read_bytes()
if sha256(src).hexdigest() != "a370d2155efa5366f4a485638f0ecac760984a0487d1d761f2c93781851e6ca5":
    raise SystemExit("review #46 before regenerating")
s = src.decode()
s = s[s.index("#if !defined(__AVX512"):]
s = s.replace('#include "../enum-trivial/fp32v3.c"', '#error "Requires AVX-512BW and VPOPCNTDQ"', 1)
s = s.replace("  /* q(y)=", """  /* A fixed symmetric shear spreads the 12-bit projection. */
#ifndef WALSH_NO_SHEAR
  for(int i=0;i<16;i++){
    for(int j=0;j<16;j++) if((0x9e3779b9u*(1u+17*(i+j)+i*j))&0x40000000u){
      basis[i]^=basis[16+j]; dual[i]^=dual[16+j];
    }
  }
#endif
  /* q(y)=""")
s = s.replace(", key[LINES+16], form[LINES]", "")
s = s[:s.index("static _Alignas(64) uint8_t tab")] + "static long tv[256];\n" + s[s.index("struct frame {"):]
s = s[:s.index("__attribute__((noinline)) static void count")] + '#include "walsh8.h"\n' + s[s.index("int main(int argc"):]
s = s[:s.index("  /* p の各ビット")] + """  if(!reduced(topmin,&tgen,&tsc)){
    fprintf(stderr,"check failed: reconstruction or overflow\\n");
    return 2;
  }
  if(ntop) qsort(top,ntop,sizeof(*top),compare);
  long *hist0=tv;
""" + s[s.index("  long pairs_even="):]
s = s[:s.index("  if(getenv(\"FPV\"))")] + """  if(getenv("FPV")) fprintf(stderr,"gen+count %.4f scan %.4f\\n",tgen,tsc);
  return 0;
}
#endif"""
s = s.replace("#undef main", '#undef main\n#include "centres.h"\n#include "map.h"')
s = s.replace("long nodes=enumerate(4.0);", """double selected=now();
  long nodes=blocked_enum(4.0);
  double enumerated=now();""")
s = s.replace("if(sel && unselect())", "if(sel && map_back())")
s = s.replace("  long cnt[5]", r"""  if(getenv("FPV")) fprintf(stderr,"select %.5f enumerate %.5f map %.5f\n",
      selected-t0,enumerated-selected,t1-enumerated);
  long cnt[5]""")
print(s)
