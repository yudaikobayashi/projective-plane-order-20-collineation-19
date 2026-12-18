# geo.py - checks by the geometric definition only, independently of vsearch3.
#  verify N k < log : from the psi of each SOL line, builds the n^2+n+1 points and lines and checks that every 2 points lie on exactly one line.
#  brute N k        : fixes pencils and edges and places psi_j(x) cell by cell (the only condition: two points lie on at most one line). Counts solutions.
import sys
from itertools import combinations


def base_lines(N, k):
    pts = {}
    def P(name):
        if name not in pts:
            pts[name] = len(pts)
        return pts[name]
    V = [P(('V', a)) for a in range(3)]
    S = [[P(('s', a, c)) for c in range(N)] for a in range(3)]
    G = [[P(('g', x, y)) for y in range(N)] for x in range(N)]
    lines = []
    lines.append([V[1], V[2]] + S[0])
    lines.append([V[0], V[2]] + S[1])
    lines.append([V[0], V[1]] + S[2])
    for c in range(N):
        lines.append([V[0], S[0][c]] + [G[c][y] for y in range(N)])
        lines.append([V[1], S[1][c]] + [G[x][c] for x in range(N)])
        lines.append([V[2], S[2][c]] + [G[x][y] for x in range(N) for y in range(N) if ((1 - k) * x + k * y) % N == c])
    return pts, S, G, lines


def general_line(N, k, S, G, psi, j, e):
    return [S[0][e % N], S[1][(j + e) % N], S[2][(k * j + e) % N]] + [G[(x + e) % N][(psi[j][x] + e) % N] for x in range(1, N)]


def verify(N, k, psi):
    pts, S, G, lines = base_lines(N, k)
    for j in range(N):
        for e in range(N):
            lines.append(general_line(N, k, S, G, psi, j, e))
    v = len(pts)
    n = N + 1
    assert v == n * n + n + 1 and len(lines) == v
    if any(len(set(L)) != n + 1 for L in lines):
        return False
    cnt = {}
    for L in lines:
        for a, b in combinations(sorted(L), 2):
            cnt[(a, b)] = cnt.get((a, b), 0) + 1
    return len(cnt) == v * (v - 1) // 2 and all(c == 1 for c in cnt.values())


def brute(N, k):
    pts, S, G, lines = base_lines(N, k)
    covered = set()
    for L in lines:
        for a, b in combinations(sorted(L), 2):
            assert (a, b) not in covered
            covered.add((a, b))
    # point set of the interior line l_j + e (starting from its 3 points on the edges)
    glines = {}
    for j in range(N):
        for e in range(N):
            glines[(j, e)] = [S[0][e], S[1][(j + e) % N], S[2][(k * j + e) % N]]
            for a, b in combinations(sorted(glines[(j, e)]), 2):
                if (a, b) in covered:
                    return 'base-conflict'
                covered.add((a, b))
    cells = [(j, x) for j in range(N) for x in range(1, N)]
    psi = [[0] * N for _ in range(N)]
    sols = []

    def rec(i):
        if i == len(cells):
            if verify(N, k, psi):
                sols.append([row[:] for row in psi])
            return
        j, x = cells[i]
        for y in range(N):
            added = []
            ok = True
            for e in range(N):
                p = G[(x + e) % N][(y + e) % N]
                L = glines[(j, e)]
                for q in L:
                    key = (p, q) if p < q else (q, p)
                    if p == q or key in covered:
                        ok = False
                        break
                    covered.add(key)
                    added.append(key)
                if not ok:
                    break
                L.append(p)
                added.append(('L', j, e))
            if ok:
                psi[j][x] = y
                rec(i + 1)
            for key in reversed(added):
                if key[0] == 'L':
                    glines[(key[1], key[2])].pop()
                else:
                    covered.discard(key)
    rec(0)
    return len(sols)


if __name__ == '__main__':
    mode, N, k = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    if mode == 'brute':
        print('brute N=%d k=%d sols=%s' % (N, k, brute(N, k)))
    else:
        good = bad = 0
        for line in sys.stdin:
            if not line.startswith('SOL'):
                continue
            parts = line.split('psi:')[1].split('|')[1:]
            psi = [[0] + [int(v) for v in p.split()] for p in parts]
            if verify(N, k, psi):
                good += 1
            else:
                bad += 1
        print('verify N=%d k=%d planes=%d not_planes=%d' % (N, k, good, bad))
