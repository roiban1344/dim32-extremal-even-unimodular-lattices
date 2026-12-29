"""New labels 32.|Aut L|.k_max.a_kmax.i (Section 8.2) of the NTALs, from the NTAL rows.
Usage: python3 tools/ntal_labels.py ROWS_GLOB OUT.json  (writes {label in [D]: new label}).
The index i numbers the lattices that share the first four fields by (a_kmax, ..., a_2), smaller first."""
import gzip,json,glob,collections,sys
rows=[]
for f in sorted(glob.glob(sys.argv[1])):
    for l in gzip.open(f,'rt'):
        r=json.loads(l); a=r['a']; k=r['k_max']
        assert len(a)==k and a[k-1]>0, (len(a),k); a=[None]+a
        rows.append((int(r['aut_order']),k,a,r['label_v2'],r['label']))
g=collections.defaultdict(list)
for aut,k,a,old,lab in rows: g[(aut,k,a[k])].append((tuple(a[k:1:-1]),old,lab))
out={}
for key,L in g.items():
    L.sort()
    assert len(set(x[0] for x in L))==len(L)
    for i,(t,old,lab) in enumerate(L,1):
        new='32.%d.%d.%d.%d'%(key[0],key[1],key[2],i)
        assert lab.rsplit('.',1)[0]==new.rsplit('.',1)[0],(lab,new)
        out[old]=new
json.dump(out,open(sys.argv[2],'w'))
print(len(rows),len(out))
