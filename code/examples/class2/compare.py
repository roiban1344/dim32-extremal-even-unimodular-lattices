"""Compare the example's outputs with the expected ones. usage: python3 compare.py WORK EXPECTED"""
import json, os, sys

work, exp = sys.argv[1:3]
got = [json.loads(l) for l in open(os.path.join(work, 'out', 'k13_2_t0_r30_84.jsonl'))]
ref = {tuple(r['rep']): r for r in map(json.loads, open(os.path.join(exp, 'class2-r30.jsonl')))}
bad = [r['row'] for r in got if tuple(r['row']) not in ref or (r['fp'], r['verdict']) != (ref[tuple(r['row'])]['fp'], ref[tuple(r['row'])]['verdict'])]
final = json.load(open(os.path.join(work, 'final.json'))); want = json.load(open(os.path.join(exp, 'final.json')))
diff = {k: (final.get(k), v) for k, v in want.items() if final.get(k) != v}
print(json.dumps(dict(rows=len(got), expected_rows=len(ref), rows_differing=len(bad), final_fields_differing=diff)))
sys.exit(0 if len(got) == len(ref) and not bad and not diff else 1)
