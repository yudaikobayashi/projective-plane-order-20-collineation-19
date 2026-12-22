# Review check of LOG.md sections 1-5.1 on PG(2,q), q = 4, 8 (q = 16 optional, slow).
# Homology psi = diag(lam,1,1): centre P=(1,0,0), axis L: x0=0.
import sys, itertools, cmath
q = int(sys.argv[1]) if len(sys.argv) > 1 else 8
POLY = {4: 0b111, 8: 0b1011, 16: 0b10011}[q]
m_deg = q.bit_length() - 1
def mul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & q: a ^= POLY
    return r
INV = [0] * q
for a in range(1, q):
    for b in range(1, q):
        if mul(a, b) == 1: INV[a] = b
def frob(a, e):
    for _ in range(e): a = mul(a, a)
    return a
def norm(v):
    for x in v:
        if x:
            i = INV[x]; return tuple(mul(i, y) for y in v)
vecs = [v for v in itertools.product(range(q), repeat=3) if any(v)]
pts = sorted(set(norm(v) for v in vecs)); pidx = {p: i for i, p in enumerate(pts)}
lns = pts[:]  # line [a,b,c]
N = len(pts)
def dot(a, b):
    r = 0
    for x, y in zip(a, b): r ^= mul(x, y)
    return r
inc = [[dot(l, p) == 0 for p in pts] for l in lns]
lpts = [frozenset(i for i in range(N) if inc[l][i]) for l in range(N)]
lidx = {s: i for i, s in enumerate(lpts)}
def line_through(a, b):
    for l in range(N):
        if a in lpts[l] and b in lpts[l]: return l
def meet(l1, l2):
    s = lpts[l1] & lpts[l2]; assert len(s) == 1; return next(iter(s))
def mat_perm(M, e=0):
    pp = []
    for p in pts:
        x = tuple(frob(c, e) for c in p)
        y = tuple(dot(row, x) for row in M)
        pp.append(pidx[norm(y)])
    lp = [lidx[frozenset(pp[i] for i in lpts[l])] for l in range(N)]
    return pp, lp
lam = 2
psi = mat_perm([[lam, 0, 0], [0, 1, 0], [0, 0, 1]])
P = pidx[(1, 0, 0)]; L = lidx[lpts[[l for l in range(N) if lns[l] == (1, 0, 0)][0]]]
A = sorted(lpts[L]); n1 = q - 1  # A_0..A_q
PA = [line_through(P, a) for a in A]
def ppow(perm, h):
    pp, lp = perm
    def f(x, ispt):
        for _ in range(h % n1): x = (pp if ispt else lp)[x]
        return x
    return f
def psiP(x, h):
    for _ in range(h % n1): x = psi[0][x]
    return x
def psiL(x, h):
    for _ in range(h % n1): x = psi[1][x]
    return x
# standard form with base A_0
Q00 = [x for x in lpts[PA[0]] if x not in (P, A[0])][0]
l00 = [l for l in range(N) if A[0] in lpts[l] and l not in (L, PA[0])][0]
Qb = [Q00] + [meet(PA[k], l00) for k in range(1, q + 1)]
lb = [l00] + [line_through(A[i], Q00) for i in range(1, q + 1)]
Q = {(k, h): psiP(Qb[k], h) for k in range(q + 1) for h in range(n1)}
Qinv = {v: k for k, v in Q.items()}
ln = {(i, r): psiL(lb[i], r) for i in range(q + 1) for r in range(n1)}
lninv = {v: k for k, v in ln.items()}
w = {}
for i in range(q + 1):
    for k in range(q + 1):
        if i != k:
            hs = [h for h in range(n1) if Q[(k, h)] in lpts[lb[i]]]; assert len(hs) == 1; w[i, k] = hs[0]
assert all(w[0, k] == 0 for k in range(1, q + 1)) and all(w[i, 0] == 0 for i in range(1, q + 1))
print("standard form symmetric:", all(w[i, k] == w[k, i] for (i, k) in w))
# delta
def dP(x):
    if x == P: return L
    if x in A: return PA[A.index(x)]
    k, h = Qinv[x]; return ln[(k, (-h) % n1)]
def dL(l):
    if l == L: return P
    if l in PA: return A[PA.index(l)]
    i, r = lninv[l]; return Q[(i, (-r) % n1)]
ok = all((x in lpts[l]) == (dL(l) in lpts[dP(x)]) for x in range(N) for l in range(N))
print("delta polarity:", ok, " absolute points:", sum(x in lpts[dP(x)] for x in range(N)),
      " all on L:", all(x in lpts[L] for x in range(N) if x in lpts[dP(x)]))
c = lambda i, k: w[i, k]
# enumerate diag(1,B) sigma^e
els = []
for a, b, cc, d in itertools.product(range(q), repeat=4):
    if mul(a, d) ^ mul(b, cc) == 0: continue
    for e in range(m_deg):
        els.append(mat_perm([[1, 0, 0], [0, a, b], [0, cc, d]], e))
def compose(g, h):  # g after h
    return [g[0][x] for x in h[0]], [g[1][x] for x in h[1]]
ident = (list(range(N)), list(range(N)))
def order(g):
    o, x = 1, g
    while x != ident: x = compose(g, x); o += 1
    return o
def mult(g):  # g psi g^-1 = psi^u
    for u in range(1, n1):
        if all(g[0][psi[0][x]] == psiP(g[0][x], u) for x in range(N)): return u
inK = lambda g: all(dP(g[0][x]) == g[1][dP(x)] for x in range(N))
data = [(g, mult(g)) for g in els]
C = [g for g, u in data if u == 1]
K = [g for g, u in data if inK(g)]
print("|N(H) part enumerated| =", len(els), " |C(psi)| =", len(C), " |K| =", len(K))
print("multipliers occurring:", sorted(set(u for _, u in data)), " inverting psi:", sum(1 for _, u in data if u == n1 - 1))
from math import gcd
# H2
bad = [g for g in C if g[0][A[0]] == A[0] and gcd(order(g), n1) == 1 and compose(g, g) != ident]
print("H2 violations:", len(bad))
# H3: involutions in C(psi) with centre A_0 (fix PA_0 pointwise)
invs = [g for g in C if order(g) == 2 and all(g[0][x] == x for x in lpts[PA[0]])]
res = []
for g in invs:
    perm = {k: A.index(g[0][A[k]]) for k in range(1, q + 1)}
    res.append(len(set(c(k, perm[k]) for k in perm)) == 1)
print("involutions with centre A_0, axis PA_0:", len(invs), " each acts as one colour:", all(res))
# multiplicity of lambda x 1 for t in K_0 (involution), j = 1
K0 = [g for g in K if mult(g) == 1]
ts = [g for g in K0 if order(g) == 2]
if ts:
    t = ts[0]
    z = cmath.exp(2j * cmath.pi / n1)
    tot = 0
    for h in range(n1):
        for e in range(2):
            g = ident
            for _ in range(h): g = compose(psi, g)
            if e: g = compose(t, g)
            tot += z ** (-h) * sum(1 for x in range(N) if g[0][x] == x)
    print("involutions in K_0:", len(ts), " multiplicity of lambda(x)1:", round((tot / (2 * n1)).real, 6), " predicted (q+2)/2 =", (q + 2) / 2)
# section 5.1 formula for elements of order 3 in K
cnt = 0; okc = True; types = []
for g in K:
    if order(g) != 3: continue
    u = mult(g); cnt += 1
    pi = [A.index(g[0][a]) for a in A]
    beta = [None] * (q + 1); alpha = [None] * (q + 1)
    for k in range(q + 1):
        kk, bb = Qinv[g[0][Qb[k]]]; assert kk == pi[k]; beta[k] = bb
        ii, aa = lninv[g[1][lb[k]]]; assert ii == pi[k]; alpha[k] = aa
    okc &= all((alpha[k] + beta[k]) % n1 == 0 for k in range(q + 1))
    okc &= all(w[pi[i], pi[k]] == (u * w[i, k] + beta[i] + beta[k]) % n1 for (i, k) in w)
    fixL = sum(pi[k] == k for k in range(q + 1)); fixall = sum(g[0][x] == x for x in range(N))
    types.append((u, fixL, fixall))
print("order-3 elements of K:", cnt, " formula alpha=-beta and w(pi i,pi k)=m w+beta_i+beta_k holds:", okc)
print("(multiplier, fixed pts on L, fixed pts total) types:", sorted(set(types)))
