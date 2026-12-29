"""Which lattices of S carry the icosian structures Lambda_1, Lambda_2 of [Cou95] = [Neb13, §3.4]?

An icosian (M-)lattice of rank 32 has the unit group SL_2(5) of the icosian ring acting by scalars; a unit h of order 5
has no fixed vector (u - 1 is invertible in the division algebra), so (L, h) has type 5-(8,0)-0. The list of type
5-(8,0)-0 in the first paper is complete (rootless Hermitian mass): nine Hermitian lattices Z_0..Z_8 with
|U(Z)| = |C(h)|. The commutant of the scalars in G_i = Aut_{Z[theta]}(Lambda_i) centralizes h, so
|C_{G_i}(h)| divides |U(Z)| for the Z that is (Lambda_i, h). ATLAS notation (O_6^-(2) is the simple group of order 25920):
  G_1 = (⊗^4 SL_2(5)):S_4,         C_{G_1}(h) ⊇ (C_10 ∘ SL_2(5)^{∘3}):S_3, order 10*120^3/8*6 = 12960000
  G_2 = SL_2(5) ⊗ 2^{1+6}_-.O_6^-(2), C_{G_2}(h) = C_10 ∘ 2^{1+6}_-.O_6^-(2), order 10*2^7*25920/2 = 16588800
usage: icosian.py REPO   (REPO = the public repository: certificates/odd-prime-masses.json, general-part-identification.json)"""
import json, sys
repo = sys.argv[1]
t = next(x for x in json.load(open(f'{repo}/certificates/odd-prime-masses.json'))['types'] if x['type'] == '5-(8,0)-0')
idf = json.load(open(f'{repo}/certificates/general-part-identification.json'))
where = {}
for c in idf['classes']:
    for e in c['list_entries']:
        if e.startswith('5-8-0-0:'): where[int(e.split(':')[1])] = c['label']
for x in idf['isometries']:
    for a, b in ((x.get('first'), x.get('second')), (x.get('second'), x.get('first'))):
        if str(a).startswith('5-8-0-0:') and str(b).startswith('32.'): where[int(a.split(':')[1])] = b
U = {p['Z']: int(p['aut_Z']) for p in t['pairs']}
assert sorted(U) == list(range(9)) and sorted(where) == list(range(9))
need = {'Lambda_1': 10 * 120**3 // 8 * 6, 'Lambda_2': 10 * 2**7 * 25920 // 2}
out = {'Z': [{'Z': z, 'U': U[z], 'lattice': where[z]} for z in range(9)]}
for name, n in need.items():
    fit = [z for z in range(9) if U[z] % n == 0]
    out[name] = {'|C_G(h)|': n, 'Z with n | |U(Z)|': fit, 'lattices': sorted({where[z] for z in fit})}
print(json.dumps(out, indent=1))
