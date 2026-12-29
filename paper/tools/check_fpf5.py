#!/usr/bin/env python3
"""Proposition p2:Proposition:7.2, the part over small groups.

For every NTAL row with |Aut L| <= 2000 and 5 | |Aut L|, generate Aut L from the
stored generators (integer matrices), check that it has |Aut L| elements, and
look for an element of order 5 with trace -8 (fixed-point-free).
Usage: check_fpf5.py ntal.0.jsonl.gz ntal.1.jsonl.gz ...
"""
import gzip, json, sys
import numpy as np

checked, found = 0, []
for fn in sys.argv[1:]:
    with gzip.open(fn, "rt") as f:
        for line in f:
            r = json.loads(line)
            n = r["aut_order"]
            if n % 5 or n > 2000:
                continue
            gens = [np.array(g, dtype=np.int64) for g in r["generators"]]
            one = np.eye(32, dtype=np.int64)
            seen = {one.tobytes(): one}
            frontier = [one]
            while frontier:
                nxt = []
                for x in frontier:
                    for g in gens:
                        y = g @ x
                        k = y.tobytes()
                        if k not in seen:
                            seen[k] = y
                            nxt.append(y)
                frontier = nxt
            assert len(seen) == n, (r["label"], len(seen), n)
            for y in seen.values():
                if np.trace(y) == -8 and (np.linalg.matrix_power(y, 5) == one).all():
                    found.append(r["label"])
                    break
            checked += 1
print(f"checked {checked} lattices; with a fixed-point-free element of order 5: {found}")
