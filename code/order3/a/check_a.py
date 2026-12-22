# check_a.py - as check_b.py, for the SOL lines of asearch (rho permutes the vertices: (u,v,w) -> (alpha w, alpha u, alpha v)): rebuilds the plane, checks it is a projective plane and that rho is a collineation.
import sys, itertools
alpha = int(sys.argv[1])
for fn in sys.argv[2:]:
    for line in open(fn):
        if not line.startswith('SOL'): continue
        head, *rs = line.split('|'); h = head.split()
        N = int(h[1][2:]); gi = h.index('g:'); fi = h.index('f:')
        g = list(map(int, h[gi+1:gi+1+N])); f = list(map(int, h[fi+1:fi+1+N])); rows = [list(map(int, r.split())) for r in rs]
        n = N+1; V = [('V', i) for i in range(3)]
        lines = [frozenset([V[1], V[2]] + [('s', 0, c) for c in range(N)]),
                 frozenset([V[0], V[2]] + [('s', 1, c) for c in range(N)]),
                 frozenset([V[0], V[1]] + [('s', 2, c) for c in range(N)])]
        pt = lambda u, v: ('g', u, v, (u + f[(v-u) % N]) % N)
        allp = [pt(u, v) for u in range(N) for v in range(N)]
        for c in range(N):
            for a in range(3): lines.append(frozenset([V[a], ('s', a, c)] + [p for p in allp if p[1+a] == c]))
        for j in range(N):
            base = [((-c) % N, (t-c) % N) for t in range(N) for c in range(1, N) if rows[t][c-1] == j]
            for e in range(N):
                lines.append(frozenset([('s', 0, e), ('s', 1, (e+j) % N), ('s', 2, (e+g[j]) % N)] + [pt((u+e) % N, (v+e) % N) for u, v in base]))
        pts = set().union(*lines)
        ok = len(pts) == n*n+n+1 and len(set(lines)) == n*n+n+1 and all(len(l) == n+1 for l in lines)
        cnt = {}
        for l in lines:
            for pr in itertools.combinations(sorted(l), 2): cnt[pr] = cnt.get(pr, 0) + 1
        ok = ok and len(cnt) == len(pts)*(len(pts)-1)//2 and set(cnt.values()) == {1}
        rho = lambda p: ('V', (p[1]+1) % 3) if p[0] == 'V' else ('s', (p[1]+1) % 3, alpha*p[2] % N) if p[0] == 's' else ('g', alpha*p[3] % N, alpha*p[1] % N, alpha*p[2] % N)
        ls = set(lines); okr = all(frozenset(map(rho, l)) in ls for l in lines)
        print(fn, 'N=%d plane' % N, ok, 'rho collineation', okr, 'fixed points', sum(1 for p in pts if rho(p) == p))
