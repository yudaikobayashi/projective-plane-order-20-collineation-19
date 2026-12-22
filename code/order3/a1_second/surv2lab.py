"""Convert SURV lines (bfm/afm output) to lab json for lift_fixed.py.  python -I surv2lab.py tag i k file_with_SURV out.json [alpha]"""
import sys, json, os
tag, i, k, src, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
d = json.load(open(f'rho_{tag}.json'))[i]
D = json.load(open(out)) if os.path.exists(out) else {}
n = 0
for line in open(src):
    if not line.startswith('SURV'): continue
    w = line.split()
    def sec(name, nxt):
        a = w.index(name) + 1; b = w.index(nxt) if nxt else len(w)
        return [int(v) for v in w[a:b]]
    lab = dict(A=d['A'], y=sec('y', 'x'), x=sec('x', 'g'), g=sec('g', 'f'), f=sec('f', None))
    if len(sys.argv) > 6: lab['alpha'] = int(sys.argv[6])
    D[f'{tag}_{i}_{k}_{n}'] = lab; n += 1
json.dump(D, open(out, 'w')); print(n, 'entries')
