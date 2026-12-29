r"""Give every longtable with a caption an \endfirsthead, so that the caption and \label are not
repeated on each page (removes the "multiply defined" warnings). Usage: python3 tools/longtable_firsthead.py FILE...
Tables that already have \endfirsthead, or no caption, are left alone."""
import re,sys,glob
tot=0
for f in sorted(sys.argv[1:]):
    s=open(f).read(); out=[]; pos=0; n=0
    for m in re.finditer(r'\\begin\{longtable\}(\{(?:[^{}]|\{(?:[^{}]|\{[^{}]*\})*\})*\})\n(.*?)\\endhead',s,re.S):
        head=m.group(2)
        if '\\endfirsthead' in head or '\\caption' not in head: continue
        cm=re.match(r'(\\caption\{.*?\}\\label\{[^}]*\}(?:\\label\{[^}]*\})*\\\\\n)(.*)',head,re.S)
        if not cm: print('skip',f,head[:80]); continue
        cap,rows=cm.groups()
        new=cap+rows+'\\endfirsthead\n\\caption[]{(continued)}\\\\\n'+rows
        out.append(s[pos:m.start(2)]); out.append(new); pos=m.end(2); n+=1
    if n:
        out.append(s[pos:]); open(f,'w').write(''.join(out)); tot+=n; print(f,n)
print(tot)
