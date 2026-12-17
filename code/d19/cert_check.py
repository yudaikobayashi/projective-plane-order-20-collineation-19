"""Third check (Python, written separately from d19.c): enumerate all row-0 patterns for N = 19 and confirm,
using the certificate cert19.txt (pattern | r), that for every pattern P there is a shift r for which
no pattern Q placed in row r is compatible with P in row 0 (condition RR). Then no table A exists."""
import sys
N = int(sys.argv[1]) if len(sys.argv) > 1 else 19
H = (N - 1) // 2; i2 = pow(2, -1, N)
def cl(x):
    x %= N; return min(x, N - x)
pats = []
def gen(cov, P):
    rest = [x for x in range(1, N) if x not in cov]
    if not rest: pats.append(tuple(P)); return
    x = rest[0]
    for y in rest[1:]:
        k = (x + y) * i2 % N; c = cl((y - x) * i2)
        if P[k] or c in P: continue
        P[k] = c; gen(cov | {x, y}, P); P[k] = 0
gen(set(), [0] * N)
print('patterns', len(pats))
def ok(P, Q, r):  # P at row 0, Q at row r
    used = {cl(r)}
    for k in range(N):
        a, b = P[k], Q[(k - r) % N]
        if a and b:
            for c in (cl(a + b), cl(a - b)):
                if c == 0 or c in used: return False
                used.add(c)
    return len(used) == H
cert = {}
for line in open('cert%d.txt' % N):
    p, r = line.split('|'); cert[tuple(map(int, p.split()))] = int(r)
assert set(cert) == set(pats), 'certificate does not list exactly the patterns'
for P in pats:
    r = cert[P]; assert 1 <= r < N
    assert not any(ok(P, Q, r) for Q in pats), P
print('all %d patterns: some shift has no compatible row -> no table A (N=%d)' % (len(pats), N))
