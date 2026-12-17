# check_d.py - check that shares no code with dsearch/dcheck.
#  (1) From the real PG(2,q) (q = 4, 8, 16, 32, 64), with E = {diag(1,a,a^-1)} and iota = swap of y and z, build the array d[t][p]
#      and check all conditions of notes/d19.md section 3.3 (the ones dsearch uses), i.e. that the conditions are not too strong.
#  (2) From the SOL lines of dsearch (file given as argument), rebuild n^2+n+1 points and lines and check that it is a projective plane.
import sys, itertools
IRRED = {2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011}
def gf(k):
    q = 1 << k; mod = IRRED[k]
    exp = [0]*(2*q); log = [0]*q; x = 1
    for i in range(q-1):
        exp[i] = x; log[x] = i; x <<= 1
        if x & q: x ^= mod
    assert x == 1
    for i in range(q-1, 2*q): exp[i] = exp[i-(q-1)]
    return q, exp, log
def from_pg(k):
    q, exp, log = gf(k); N = q-1; H = (N-1)//2; inv2 = pow(2, -1, N)
    # interior point (1:y:z) -> (a,b), a = log(y/z)/2, b = -log(yz)/2
    def ab(y, z): return ((log[y]-log[z])*inv2 % N, (-(log[y]+log[z]))*inv2 % N)
    d = [[None]*(H+1) for _ in range(N)]
    for kap in range(1, q):         # line y + z = kap x (fixed by iota)
        phi = {}
        for y in range(1, q):
            z = y ^ kap
            if z == 0: continue
            a, b = ab(y, z); assert a != 0 and a not in phi; phi[a] = b
        assert len(phi) == N-1 and all(phi[a] == phi[(-a) % N] for a in phi)
        miss = set(range(N)) - {(a+phi[a]) % N for a in phi}; assert len(miss) == 1
        j = miss.pop()
        for p in range(1, H+1):
            t = phi[p]; assert d[t][p] is None; d[t][p] = j
    return N, d
def check_conditions(N, d):
    H = (N-1)//2
    assert all(d[t][p] is not None for t in range(N) for p in range(1, H+1))
    for t in range(N):
        row = d[t][1:]; assert len(set(row)) == H                       # j distinct in a row
        cov = [(d[t][p]+s*p) % N for p in range(1, H+1) for s in (1, -1)]
        assert sorted(cov) == [x for x in range(N) if x != t]            # R1
    for p in range(1, H+1): assert len({d[t][p] for t in range(N)}) == N # D1
    flags = {j: [] for j in range(N)}
    for t in range(N):
        for p in range(1, H+1): flags[d[t][p]].append((t, p))
    for j in range(N):
        cov = [(t+s*p) % N for (t, p) in flags[j] for s in (1, -1)]
        assert sorted(cov) == [x for x in range(N) if x != j]            # dual of R1
    for t in range(N):
        for t2 in range(t+1, N):
            es = []
            for p in range(1, H+1):
                for p2 in range(1, H+1):
                    if d[t][p] == d[t2][p2]: es += [(s*p+s2*p2) % N for s in (1,-1) for s2 in (1,-1)]
            assert sorted(es) == sorted(set(range(N)) - {0, (t-t2) % N, (t2-t) % N}), (t, t2)
    for j in range(N):
        for j2 in range(j+1, N):
            es = []
            for (t, p) in flags[j]:
                for (t2, p2) in flags[j2]:
                    if t == t2: es += [(s*p+s2*p2) % N for s in (1,-1) for s2 in (1,-1)]
            assert sorted(es) == sorted(set(range(N)) - {0, (j-j2) % N, (j2-j) % N}), (j, j2)
    return True
def rebuild(N, d):
    H = (N-1)//2; n = N+1
    V = [('V', i) for i in range(3)]
    lines = [frozenset([V[1], V[2]] + [('s', 0, c) for c in range(N)]),
             frozenset([V[0], V[2]] + [('s', 1, c) for c in range(N)]),
             frozenset([V[0], V[1]] + [('s', 2, c) for c in range(N)])]
    for c in range(N):
        lines.append(frozenset([V[0], ('s', 0, c)] + [('g', c, b) for b in range(N)]))
        lines.append(frozenset([V[1], ('s', 1, c)] + [('g', a, (c-a) % N) for a in range(N)]))
        lines.append(frozenset([V[2], ('s', 2, c)] + [('g', a, (a-c) % N) for a in range(N)]))
    for j in range(N):
        phi = {}
        for t in range(N):
            for p in range(1, H+1):
                if d[t][p] == j: phi[p] = t; phi[N-p] = t
        for e in range(N):
            lines.append(frozenset([('s', 0, e), ('s', 1, (e+j) % N), ('s', 2, (e-j) % N)] +
                                   [('g', (a+e) % N, phi[a]) for a in phi]))
    pts = set().union(*lines)
    assert len(pts) == n*n+n+1 and len(set(lines)) == n*n+n+1 and all(len(l) == n+1 for l in lines)
    cnt = {}
    for l in lines:
        for pr in itertools.combinations(sorted(l), 2): cnt[pr] = cnt.get(pr, 0) + 1
    assert len(cnt) == len(pts)*(len(pts)-1)//2 and set(cnt.values()) == {1}
    return True
if __name__ == '__main__':
    if len(sys.argv) == 1:
        for k in (2, 3, 4, 5, 6):
            N, d = from_pg(k)
            print('PG(2,%d): N=%d conditions' % (1 << k, N), check_conditions(N, d), 'rebuild', rebuild(N, d),
                  'row0', d[0][1:], flush=True)
    else:
        for line in open(sys.argv[1]):
            if not line.startswith('SOL'): continue
            rows = [list(map(int, r.split())) for r in line[3:].split('|')[1:]]
            N = len(rows); d = [[None]+r for r in rows]
            print('N=%d conditions' % N, check_conditions(N, d), 'plane', rebuild(N, d))
