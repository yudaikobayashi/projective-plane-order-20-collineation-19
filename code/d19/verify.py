"""Rebuild the whole plane from a d19 (table A) or d19b (line sets) solution and check it.
Checks: every two points on exactly one line, every line has n+1 points, sigma and iota are
collineations, sigma has order N with fixed points = triangle, iota is an involution that inverts sigma
and is an elation (fixed points = one line's points). usage: python verify.py file  (reads SOL blocks)"""
import sys, itertools

def build(N, inc_interior):
    h = pow(2, -1, N)
    P = [('V', a) for a in range(3)] + [('s', a, c) for a in range(3) for c in range(N)] + [('p', x, y) for x in range(N) for y in range(N)]
    L = [('S', a) for a in range(3)] + [('l', a, c) for a in range(3) for c in range(N)] + [('m', x, y) for x in range(N) for y in range(N)]
    pid = {p: i for i, p in enumerate(P)}
    lines = []
    for l in L:
        pts = set()
        if l[0] == 'S':  # side S_a = V_b V_c, contains s_a(c)
            a = l[1]; pts |= {pid[('V', b)] for b in range(3) if b != a}; pts |= {pid[('s', a, c)] for c in range(N)}
        elif l[0] == 'l':  # pencil line p_a(u): V_a, s_a(u), interior points with u_a = u
            a, u = l[1], l[2]; pts |= {pid[('V', a)], pid[('s', a, u)]}
            for x in range(N):
                for y in range(N):
                    uu = [(x + y) * h % N, x, y]
                    if uu[a] == u: pts.add(pid[('p', x, y)])
        else:
            c1, c2 = l[1], l[2]; c0 = (c1 + c2) * h % N
            pts |= {pid[('s', 0, c0)], pid[('s', 1, c1)], pid[('s', 2, c2)]}
            for x in range(N):
                for y in range(N):
                    if inc_interior(x, y, c1, c2): pts.add(pid[('p', x, y)])
        lines.append(frozenset(pts))
    return P, L, pid, lines

def check(N, inc):
    n = N + 1
    P, L, pid, lines = build(N, inc)
    v = len(P)
    assert all(len(l) == n + 1 for l in lines), 'line size'
    cnt = {}
    for l in lines:
        for a, b in itertools.combinations(sorted(l), 2):
            cnt[(a, b)] = cnt.get((a, b), 0) + 1
    assert len(cnt) == v * (v - 1) // 2 and all(c == 1 for c in cnt.values()), 'pairs'
    lset = set(lines)
    def sig(p):
        if p[0] == 'V': return p
        if p[0] == 's': return ('s', p[1], (p[2] + 1) % N)
        return ('p', (p[1] + 1) % N, (p[2] + 1) % N)
    def iot(p):
        if p[0] == 'V': return ('V', [0, 2, 1][p[1]])
        if p[0] == 's': return ('s', [0, 2, 1][p[1]], (-p[2]) % N)
        return ('p', (-p[2]) % N, (-p[1]) % N)
    for f in (sig, iot):
        img = {frozenset(pid[f(P[i])] for i in l) for l in lines}
        assert img == lset, 'not a collineation'
    fixs = [p for p in P if sig(p) == p]; assert len(fixs) == 3
    fixi = [pid[p] for p in P if iot(p) == p]
    assert all(iot(iot(p)) == p for p in P)
    assert all(iot(sig(iot(p))) == [q for q in P if sig(q) == p][0] for p in P)  # iota sigma iota = sigma^-1
    assert any(set(fixi) <= l for l in lines) and len(fixi) == n + 1, 'iota not an elation'
    return True

def main(fn):
    txt = open(fn).read().split('SOL ')[1:]
    for blk in txt:
        ls = blk.strip().split('\n'); N = int(ls[0].split('=')[1]); body = ls[1:1 + N]
        h = pow(2, -1, N)
        if ',' in body[0]:  # d19b: line sets through (0,w)
            R = [set(tuple(map(int, t.split(','))) for t in row.split()) for row in body]
            inc = lambda x, y, c1, c2: ((c1 - x) % N, (c2 - x) % N) in R[(y - x) % N]
        else:  # d19: A[r][k] class; point (s,s+w), r = w/2; line (t,t+z), k = z/2; s - t in k - r +- a
            A = [list(map(int, row.split())) for row in body]
            def inc(x, y, c1, c2):
                w, z = (y - x) % N, (c2 - c1) % N; r, k = w * h % N, z * h % N; a = A[r][k]
                return a != 0 and (x - c1) % N in {(k - r + a) % N, (k - r - a) % N}
        check(N, inc)
        print('N=%d solution: projective plane of order %d, sigma/iota OK, iota elation' % (N, N + 1))

main(sys.argv[1])
