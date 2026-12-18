# check_k.py - rebuilds the n^2+n+1 points and n^2+n+1 lines from the SOL lines of ksearch2 and checks that they form a projective plane (no code shared with ksearch2).
# Coordinates: interior points (x,y); pencils x=c, y=c, (1-k)x+ky=c. The points of the base line l_j are (-c, t-c) for each (t,c) with d[t][c]=j. l_j+e is the translate by (e,e).
import sys, itertools
for fn in sys.argv[1:]:
    for line in open(fn):
        if not line.startswith('SOL'): continue
        k = int(line.split()[1][2:]); rows = [list(map(int, r.split())) for r in line.split('|')[1:]]
        N = len(rows); n = N+1
        V = [('V', i) for i in range(3)]
        lines = [frozenset([V[1], V[2]] + [('s', 0, c) for c in range(N)]),
                 frozenset([V[0], V[2]] + [('s', 1, c) for c in range(N)]),
                 frozenset([V[0], V[1]] + [('s', 2, c) for c in range(N)])]
        for c in range(N):
            lines.append(frozenset([V[0], ('s', 0, c)] + [('g', c, y) for y in range(N)]))
            lines.append(frozenset([V[1], ('s', 1, c)] + [('g', x, c) for x in range(N)]))
            lines.append(frozenset([V[2], ('s', 2, c)] + [('g', x, y) for x in range(N) for y in range(N) if ((1-k)*x+k*y-c) % N == 0]))
        for j in range(N):
            base = [((-c) % N, (t-c) % N) for t in range(N) for c in range(1, N) if rows[t][c-1] == j]
            for e in range(N):
                lines.append(frozenset([('s', 0, e), ('s', 1, (e+j) % N), ('s', 2, (e+k*j) % N)] + [('g', (x+e) % N, (y+e) % N) for x, y in base]))
        pts = set().union(*lines)
        ok = len(pts) == n*n+n+1 and len(set(lines)) == n*n+n+1 and all(len(l) == n+1 for l in lines)
        cnt = {}
        for l in lines:
            for pr in itertools.combinations(sorted(l), 2): cnt[pr] = cnt.get(pr, 0) + 1
        ok = ok and len(cnt) == len(pts)*(len(pts)-1)//2 and set(cnt.values()) == {1}
        print(fn, 'N=%d k=%d plane' % (N, k), ok)
