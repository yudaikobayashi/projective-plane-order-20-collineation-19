"""For each A (canonical forms of the orbit matrices, from a separate enumeration; see ../README.md), find rho classes (order-3 automorphisms, 1 fixed row and col),
save (A, pi, pi') to rho_<tag>.json.  Resumable (skips if done).  python -I rho_prep.py in.json tag"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import idle
from canon import rho_classes
src, tag = sys.argv[1], sys.argv[2]
out = os.path.join(HERE, f'rho_{tag}.json')
As = json.load(open(src))
f = int(sys.argv[3]) if len(sys.argv) > 3 else 1
res = json.load(open(out)) if os.path.exists(out) else []
t0 = time.time()
for i in range(len(res), len(As)):
    A = As[i]
    reps, na = rho_classes(A, f)
    res.append({'i': i, 'A': A, 'aut': na, 'rho': [[list(p), list(q)] for p, q in reps]})
    if i % 50 == 0 or i == len(As) - 1:
        json.dump(res, open(out, 'w'))
        print(f'{i+1}/{len(As)} {time.time()-t0:.0f}s', idle.banner(), flush=True)
json.dump(res, open(out, 'w'))
from collections import Counter
print('rho classes per A:', Counter(len(r['rho']) for r in res), ' |Aut| dist:', Counter(r['aut'] for r in res).most_common(8))
