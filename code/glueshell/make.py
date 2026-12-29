"""Add an optional glue-table input to the existing Walsh scanner."""
import hashlib
from pathlib import Path
import subprocess
import sys

src = Path(__file__).resolve().parents[1]/'walsh8'/'make.py'
s = subprocess.check_output([sys.executable, src]).decode()
if hashlib.sha256(s.encode()).hexdigest() != '3985e9beced9b4684375bd8ba8aaa583c8a1010e28c14ce669473eb71cd47946':
    raise SystemExit('review scanner changes first')
s = s.replace('#include "walsh8.h"', '#include "walsh8.h"\n#include "shell.h"')
i, j = s.index('  int tries='), s.index('  long cnt[5]')
old = s[i:j].replace('long nodes=', 'nodes=').replace('double t1=', 't1=')
s = s[:i] + '''  long nodes=0;
  double t1;
  if(argc==3 && !strcmp(argv[1],"--glue")){
    if(!glue_shell(argv[2])) return 2;
    t1=now();
  }else{
''' + old + '  }\n' + s[j:]
s = s.replace('  int n=nX;', '  if(getenv("SHELL_CHECK_ONLY")) return 0;\n  int n=nX;')
print(s)
