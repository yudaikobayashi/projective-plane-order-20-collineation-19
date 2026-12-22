# Independent check: rebuild the plane from each "SOL" block printed by bfree (BF_DUMP=1) and verify the axioms.
# Cyclic E = Z_N only. Shares no code with bfree.c.
import sys, itertools
def check(N, g, f, dl):
    V = [('V', a) for a in range(3)]
    pts = V + [('s', a, u) for a in range(3) for u in range(N)] + [('p', u, v) for u in range(N) for v in range(N)]
    lines = []
    for a in range(3):  # sides: the two other vertices and the points s_a(u)
        lines.append({('V', b) for b in range(3) if b != a} | {('s', a, u) for u in range(N)})
    for u in range(N):
        lines.append({('V', 0), ('s', 0, u)} | {('p', u, v) for v in range(N)})
        lines.append({('V', 1), ('s', 1, u)} | {('p', x, u) for x in range(N)})
        lines.append({('V', 2), ('s', 2, u)} | {('p', x, v) for x in range(N) for v in range(N) if (x + f[(v - x) % N]) % N == u})
    gen = {}
    for c0 in range(N):
        for c1 in range(N):
            gen[(c0, c1)] = {('s', 0, c0), ('s', 1, c1), ('s', 2, (c0 + g[(c1 - c0) % N]) % N)}
    for t in range(N):
        for c in range(1, N):
            j = dl[t][c - 1]
            for e in range(N):
                gen[((c + e) % N, (c + e + j) % N)].add(('p', e, (t + e) % N))
    lines += list(gen.values())
    n = N + 1
    assert len(pts) == n * n + n + 1 and len(lines) == n * n + n + 1
    assert all(len(l) == n + 1 for l in lines), "line size"
    cnt = {}
    for l in lines:
        for a, b in itertools.combinations(sorted(l), 2):
            cnt[(a, b)] = cnt.get((a, b), 0) + 1
    assert len(cnt) == len(pts) * (len(pts) - 1) // 2 and all(v == 1 for v in cnt.values()), "two points, one line"
    return True
tok = sys.stdin.read().split('\n'); i = 0; ok = 0
while i < len(tok):
    if tok[i].startswith('SOL'):
        N = int(tok[i].split()[1])
        g = list(map(int, tok[i + 1].split())); f = list(map(int, tok[i + 2].split()))
        dl = [list(map(int, tok[i + 3 + t].split())) for t in range(N)]
        check(N, g, f, dl); ok += 1; i += 3 + N
    else: i += 1
print("planes verified:", ok)
