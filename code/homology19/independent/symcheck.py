"""Check the symmetry maps on explicit matrices.
For random w satisfying (R) + normalisation + valid first row, apply each generator as an explicit
map on matrices (relabel / gauge / scale), and check: w' symmetric, satisfies (R) with the same pi,m,
satisfies normalisation, the per-pair "number of distinct differences" multiset is preserved
(so (D) is preserved), and the class key (vclasses canonical form) of w' equals that of w.
Also applies the generators to the actual N=7 solutions and checks (D) holds for the image.
usage: python symcheck.py CASE N trials
"""
import sys, random, math, ctypes, itertools, subprocess
k32 = ctypes.windll.kernel32
k32.SetPriorityClass(k32.GetCurrentProcess(), 0x40)
case, N, trials = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
V = N + 2
m = 1 if case in ('A', 'T') else min(x for x in range(2, N) if x ** 3 % N == 1)
units = [u for u in range(1, N) if math.gcd(u, N) == 1]
pi = list(range(V))
if case in ('A', 'B2', 'B1'):
    for c in range(0 if case != 'B1' else 1, V // 3):
        pi[3*c], pi[3*c+1], pi[3*c+2] = 3*c+1, 3*c+2, 3*c
else:
    for p in range(1, (N + 1) // 2 + 1): pi[2*p-1], pi[2*p] = 2*p, 2*p-1
C = V // 3 - 1

def check_R(w):
    return all(w[pi[i]][pi[k]] == m * w[i][k] % N for i in range(V) for k in range(V) if i != k)
def check_sym(w):
    return all(w[i][k] == w[k][i] for i in range(V) for k in range(V) if i != k)
def check_norm(w):
    if case in ('A', 'B2'): return w[0][1] == 0 and all(w[0][3*c] == 0 for c in range(1, C + 1))
    if case == 'B1': return all(w[0][3*c] == 0 for c in range(1, C + 1))
    return all(w[0][k] == 0 for k in range(1, V)) and all(w[2*p-1][2*p] == 0 for p in range(1, (N+1)//2 + 1))
def profile(w):
    return sorted(len({(w[i][k] - w[j][k]) % N for k in range(V) if k not in (i, j)}) for i in range(V) for j in range(i + 1, V))
def isD(w):
    return all(x == N for x in profile(w))

def random_w(first):
    """first: dict (i,k)->v for first-row pairs; fill the rest of the orbits randomly, consistent with (R)."""
    w = [[None] * V for _ in range(V)]
    for i in range(V): w[i][i] = -1
    def fill(i, k, v):
        a, b, x = i, k, v
        while True:
            if w[a][b] is not None:
                assert w[a][b] == x, "orbit inconsistency"; return
            w[a][b] = w[b][a] = x
            a, b, x = pi[a], pi[b], m * x % N
    for (i, k), v in first.items(): fill(i, k, v)
    for i in range(V):
        for k in range(i + 1, V):
            if w[i][k] is None:
                # allowed values: x with m^L x = x
                a, b, L = pi[i], pi[k], 1
                while {a, b} != {i, k}: a, b, L = pi[a], pi[b], L + 1
                allowed = [x for x in range(N) if (pow(m, L, N) * x - x) % N == 0]
                fill(i, k, random.choice(allowed))
    return w

def relabel(w, s):  # w'(s i, s k) = w(i,k)
    w2 = [[-1] * V for _ in range(V)]
    for i in range(V):
        for k in range(V):
            if i != k: w2[s[i]][s[k]] = w[i][k]
    return w2
def gauge(w, b):
    return [[-1 if i == k else (w[i][k] - b[i] - b[k]) % N for k in range(V)] for i in range(V)]
def scale(w, u):
    return [[-1 if i == k else u * w[i][k] % N for k in range(V)] for i in range(V)]

# class key, same canonical form as vclasses.py (re-implemented here on the matrix)
def rotc(t): i = t.index(min(t)); return t[i:] + t[:i]
def key(w):
    if case in ('A', 'B2'):
        S = []
        for c in range(1, C + 1):
            b, g = w[0][3*c+1], w[0][3*c+2]
            S.append(rotc(((-m * g) % N, b, (g - m * b) % N)))
        imgs = set()
        for u in units:
            for fl in ((0, 1) if case == 'A' else (0,)):
                T = []
                for (x, y, z) in S:
                    if fl: x, y, z = (-y) % N, (-x) % N, (-z) % N
                    T.append(rotc((u*x % N, u*y % N, u*z % N)))
                imgs.add(tuple(sorted(T)))
        return min(imgs)
    if case == 'B1':
        def bp(a, e): return min((a * pow(m, t, N) % N, e * pow(m, t, N) % N) for t in range(3))
        P = [(w[1][3*c], w[2][3*c]) for c in range(1, C + 1)]
        return min(tuple(sorted(bp(u * (e if sw else a), u * (a if sw else e)) for a, e in P)) for u in units for sw in (0, 1))
    P = [(w[1][2*q-1], w[1][2*q]) for q in range(2, (N + 1) // 2 + 1)]
    return min(tuple(sorted(tuple(sorted((u*x % N, u*y % N))) for x, y in P)) for u in units)

def gens(w):
    """yield (name, w') for each generator, applied explicitly."""
    out = []
    for u in units: out.append((f"S3 u={u}", scale(w, u)))
    if case in ('A', 'B2', 'B1'):
        for c1 in range(1, C + 1):
            for c2 in range(c1 + 1, C + 1):
                s = list(range(V))
                for t in range(3): s[3*c1+t], s[3*c2+t] = 3*c2+t, 3*c1+t
                out.append((f"S1 swap {c1},{c2}", relabel(w, s)))
        for c in range(1, C + 1):
            for direction in (1, 2):
                s = list(range(V))
                for t in range(3): s[3*c+t] = 3*c + (t + direction) % 3
                w2 = relabel(w, s)
                if case in ('A', 'B2'):
                    beta = w2[0][3*c]
                    b = [0] * V
                    for t in range(3): b[3*c+t] = beta * pow(m, t, N) % N
                    w2 = gauge(w2, b)
                out.append((f"S2 cycle {c} dir {direction}", w2))
    if case == 'A':
        s = list(range(V))
        for c in range(0, C + 1): s[3*c+1], s[3*c+2] = 3*c+2, 3*c+1
        out.append(("S4", relabel(w, s)))
    if case == 'B1':
        s = list(range(V)); s[1], s[2] = 2, 1
        out.append(("S6", relabel(w, s)))
    if case == 'T':
        k = (N + 1) // 2
        for p in range(2, k + 1):
            s = list(range(V)); s[2*p-1], s[2*p] = 2*p, 2*p-1
            out.append((f"T swap in {p}", relabel(w, s)))
            for q in range(p + 1, k + 1):
                s = list(range(V)); s[2*p-1], s[2*q-1], s[2*p], s[2*q] = 2*q-1, 2*p-1, 2*q, 2*p
                out.append((f"T perm {p},{q}", relabel(w, s)))
    return out

# first-row samplers (random valid normalised first rows)
nz = list(range(1, N))
def sample_first():
    while True:
        if case in ('A', 'B2'):
            vals = random.sample(nz, len(nz))  # try random b,g
            bg = [(random.randrange(N), random.randrange(N)) for _ in range(C)]
            # rejection sampling is slow for N=19; build from random triples greedily instead
            used = set(); f = {}; ok = True
            for c in range(1, C + 1):
                cand = [(b, g) for b in nz for g in nz
                        if len({(-m*g) % N, b, (g - m*b) % N} - {0} - used) == 3]
                if not cand: ok = False; break
                b, g = random.choice(cand)
                used |= {(-m*g) % N, b, (g - m*b) % N}
                f[(0, 3*c+1)] = b; f[(0, 3*c+2)] = g
            if not ok: continue
            f[(0, 1)] = 0
            for c in range(1, C + 1): f[(0, 3*c)] = 0
            return f
        if case == 'B1':
            def cos(x): return min(x * pow(m, t, N) % N for t in range(3))
            A, E, D = set(), set(), set(); f = {}; ok = True
            for c in range(1, C + 1):
                cand = [(a, e) for a in nz for e in nz if (a - e) % N and cos(a) not in A and cos(e) not in E and cos((a - e) % N) not in D]
                if not cand: ok = False; break
                a, e = random.choice(cand); A.add(cos(a)); E.add(cos(e)); D.add(cos((a - e) % N))
                f[(1, 3*c)] = a; f[(2, 3*c)] = e
            if not ok: continue
            for c in range(1, C + 1): f[(0, 3*c)] = 0
            f[(0, 1)] = 0; f[(0, 2)] = 0; f[(1, 2)] = 0
            return f
        if case == 'T':
            used, diffs, f = set(), set(), {}; ok = True
            for q in range(2, (N + 1) // 2 + 1):
                cand = [(x, y) for x in nz for y in nz if x != y and x not in used and y not in used
                        and (x - y) % N not in diffs and (y - x) % N not in diffs]
                if not cand: ok = False; break
                x, y = random.choice(cand); used |= {x, y}; diffs |= {(x - y) % N, (y - x) % N}
                f[(1, 2*q-1)] = x; f[(1, 2*q)] = y
            if not ok: continue
            for k in range(1, V): f[(0, k)] = 0
            for p in range(1, (N + 1) // 2 + 1): f[(2*p-1, 2*p)] = 0
            return f

random.seed(12345)
bad = 0; ngen = 0
for tr in range(trials):
    w = random_w(sample_first())
    assert check_R(w) and check_sym(w) and check_norm(w)
    K = key(w); P = profile(w)
    for name, w2 in gens(w):
        ngen += 1
        okk = check_sym(w2) and check_R(w2) and check_norm(w2) and profile(w2) == P and key(w2) == K
        if not okk:
            bad += 1
            print("FAIL", name, check_sym(w2), check_R(w2), check_norm(w2), profile(w2) == P, key(w2) == K)
print(f"case={case} N={N} m={m}: random trials={trials}, generator applications={ngen}, failures={bad}")

# actual solutions, if a solution file is given
if len(sys.argv) > 4:
    nsol = 0; bad2 = 0
    for l in open(sys.argv[4]):
        a = list(map(int, l.split())); w = [a[i*V:(i+1)*V] for i in range(V)]
        assert check_R(w) and check_sym(w) and check_norm(w) and isD(w), "solution file entry is not a solution"
        nsol += 1
        for name, w2 in gens(w):
            if not (isD(w2) and check_R(w2) and check_norm(w2)): bad2 += 1
    print(f"  solutions in file={nsol} (all independently verified), image failures={bad2}")
