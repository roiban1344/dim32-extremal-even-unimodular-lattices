"""Reuse #46 enumeration, coordinate changes, AVX-512 loop, and output format."""
import sys
from pathlib import Path
import hashlib

here = Path(__file__).resolve().parent
s = (here.parent / "q060/fp2color.c").read_bytes()
if hashlib.sha256(s).hexdigest() != "a370d2155efa5366f4a485638f0ecac760984a0487d1d761f2c93781851e6ca5":
    raise SystemExit("review #46 before regenerating")
s = s.decode().replace('#include "../enum-trivial/fp32v3.c"',
                       '#error "Requires AVX-512 BW and VPOPCNTDQ"', 1)
s = s[s.index("#if !defined(__AVX512"):]
s = "#define ALL_PAIRS\n" + s
if sys.argv[1:] == ["walsh"]:
    # Only retain the shared coordinate and output functions for this variant.
    s = s[:s.index("__attribute__((noinline)) static void count")] + '#include "walsh.h"\n' + s[s.index("int main(int argc"):]
    s = s.replace(", key[LINES+16], form[LINES]", "")
    s = s[:s.index("static _Alignas(64) uint8_t tab")] + s[s.index("static long tv[256]"):]
    s = s.replace("tv[256], nz,", "tv[256],")
elif not sys.argv[1:]:
    s = s.replace("typedef uint32_t word;", """typedef uint32_t word;
    #ifndef PROJ
    #define PROJ 4
    #endif
    #ifndef DEPTH
    #define DEPTH PROJ
    #endif
    #if PROJ < 1 || PROJ > DEPTH || DEPTH > PL
    #error "choose 1 <= PROJ <= DEPTH <= PL"
    #endif
    #define CUT (1u << (PL-PROJ))
    #define CORE (1u << (PL-DEPTH))
    static long outer;
    static int order32[73440];""")
    s = s.replace("tv[256], nz,", "tv[256],").replace("b[j]=y[v];", "order32[j]=v; b[j]=y[v];")
    s = s.replace("unsigned h=g^p;", """if(g<CUT) continue;  /* p>=CUT, so h outside the kernel */
          unsigned h=g^p;""")
    s = s.replace("stop=st[h+1];", "stop=st[h+1];\n      outer+=(long)(end-a)*(stop-st[h]);")
    s = s[:s.index("#ifndef ALL_PAIRS\n/* 最短類")] + '#include "restore.h"\n' + s[s.index("int main(int argc"):]
    s = s.replace("static int prepare(void){", """#ifdef ROOTS
    #include "seed.h"
    #endif
    static int prepare(void){""")
    s = s.replace("  for(int i=0;i<16;i++){", """#ifdef ROOTS
      if(!seed()) return 0;
    #endif
      for(int i=0;i<16;i++){""", 1)
    s = s.replace("  for(int i=0;i<14;i++){", """#ifdef ROOTS
      highest_first();
    #else
      for(int i=0;i<14;i++){""", 1)
    s = s.replace("  /* q(y)=", "#endif\n  /* q(y)=")
else:
    raise SystemExit("make.py [walsh]")

s = s[:s.index("  /* p の各ビット")] + """  if(!reduced(topmin,&tgen,&tsc)){
    fprintf(stderr,"check failed: reconstruction or overflow\\n");
    return 2;
  }
  if(ntop) qsort(top,ntop,sizeof(*top),compare);
  long *hist0=tv;
""" + s[s.index("  long pairs_even="):]
print(s)
