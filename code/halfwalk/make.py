"""Generate a separate probe from the checkout's cleanup/build.sh output."""
from pathlib import Path
from hashlib import sha256
import sys

here = Path(__file__).resolve().parent


def read(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest()!=digest:
        raise ValueError(f'review {path} before using it')
    return data.decode()


src = read(Path(sys.argv[1]),'03e3e0dcc3e552a0f535a858a754dcd7bdca0b3a530a68e794011f34c6850a22')
centres = read(here.parent/'walsh8/centres.h','461b8031750e44fcbc7f5901382555ba7a706f3ddabd0182ed65ce5c70899cc6')
read(here.parent/'cleanup/witness.h','336f0ce2bca771b889735c7e17e283dcee42743c7009496fa69cb3c07311afd1')
read(here.parent/'enum-trivial/fp32v3.c','214879cc2aa567e4bcf0d9ba8fe67e79d876c8cdf0008054ed11f097ae423b00')
centres = centres.replace('double d=z-in->c[i]', 'if(z < -127 || z > 127) exit(2); double d=z-in->c[i]')
# Build the same hyperbolic basis as probe, then express it in the input basis.
src = src.replace('  word y[LINES];', """
  for(int i=0;i<N;i++){
      word u=0;
      for(int r=0;r<N;r++){
          word row=0;
          for(int j=0;j<N;j++) row|=(word)(UB[r][j]&1)<<j;
          u|=(word)parity(row&basis[i])<<r;
      }
      basis[i]=u;
      dual[i]=0;
      for(int r=0;r<N;r++){
          word row=0;
          for(int j=0;j<N;j++) row|=(word)(G0[r][j]&1)<<j;
          dual[i]|=(word)parity(row&u)<<r;
      }
  }
  word y[LINES];""")
print(src[:src.index('int main(void)')].replace('#include "centres.h"',
      'static uint32_t shift;\n'+centres))
print((here/'carry.h').read_text())
print('#endif')
