"""Generate first-row symmetry classes (independent implementation).
usage: python vclasses.py CASE N OUT [allrows]
  default: one line per class  "id weight nfix i k v ..."
  allrows: one line per raw normalised first row (weight 1); also writes OUT.map with "id canon_key"
"""
import sys, ctypes, itertools, math
k32 = ctypes.windll.kernel32
k32.SetPriorityClass(k32.GetCurrentProcess(), 0x40)

case, N, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
allrows = len(sys.argv) > 4 and sys.argv[4] == 'allrows'
V = N + 2
units = [u for u in range(1, N) if math.gcd(u, N) == 1]
if case in ('A', 'T'):
    m = 1
else:
    m = min(x for x in range(2, N) if x * x * x % N == 1)
nz = list(range(1, N))

def rotc(t):  # canonical rotation of a cyclic triple
    i = t.index(min(t)); return t[i:] + t[:i]

# ---------------- A / B2 ----------------
def ab_triple(b, g):
    return ((-m * g) % N, b % N, (g - m * b) % N)

def ab_images(S):
    imgs = set()
    for u in units:
        for fl in ((0, 1) if case == 'A' else (0,)):
            T = []
            for (x, y, z) in S:
                if fl: x, y, z = (-y) % N, (-x) % N, (-z) % N
                T.append(rotc((u * x % N, u * y % N, u * z % N)))
            imgs.add(tuple(sorted(T)))
    return imgs

def ab_fix(S):
    f = []
    for c, (x, y, z) in enumerate(S, 1):
        b = y; g = (-m * m * x) % N
        assert ab_triple(b, g) == (x, y, z)
        f += [(0, 3 * c + 1, b), (0, 3 * c + 2, g)]
    return f

# ---------------- B1 ----------------
def cos(x): return min(x * pow(m, t, N) % N for t in range(3))
def b1_pair(a, e): return min(((a * pow(m, t, N)) % N, (e * pow(m, t, N)) % N) for t in range(3))
def b1_images(S):
    imgs = set()
    for u in units:
        for sw in (0, 1):
            imgs.add(tuple(sorted(b1_pair(u * (e if sw else a), u * (a if sw else e)) for a, e in S)))
    return imgs
def b1_fix(S):
    f = []
    for c, (a, e) in enumerate(S, 1): f += [(1, 3 * c, a), (2, 3 * c, e)]
    return f
def b1_valid(S):
    A = [cos(a) for a, e in S]; E = [cos(e) for a, e in S if e]; D = [cos((a - e) % N) for a, e in S if (a - e) % N]
    C = len(S)
    return len(set(A)) == C and len(set(E)) == C and len(set(D)) == C and all(a for a, e in S)

# ---------------- T ----------------
def t_images(S):
    return {tuple(sorted(tuple(sorted((u * x % N, u * y % N))) for x, y in S)) for u in units}
def t_fix(S):
    f = []
    for q, (x, y) in enumerate(S, 2): f += [(1, 2 * q - 1, x), (1, 2 * q, y)]
    return f

# ---------------- enumerate S1xS2-reduced objects ----------------
def reduced_sets():
    if case in ('A', 'B2'):
        C = V // 3 - 1
        tri = {}
        for x in nz:
            for y in nz:
                z = (-m * m * x - m * y) % N
                if z and len({x, y, z}) == 3:
                    t = rotc((x, y, z)); tri.setdefault(t[0], set()).add(t)
        def rec(used, acc):
            if len(acc) == C:
                yield tuple(sorted(acc)); return
            e = min(set(nz) - used)
            for t in sorted(tri.get(e, ())):
                if used & set(t): continue
                yield from rec(used | set(t), acc + [t])
        yield from rec(set(), [])
    elif case == 'B1':
        C = V // 3 - 1
        reps = sorted({cos(x) for x in nz})
        assert len(reps) == C
        def rec(c, ecos, dcos, acc):
            if c == C:
                yield tuple(acc); return
            a = reps[c]
            for e in nz:
                if cos(e) in ecos or (a - e) % N == 0 or cos((a - e) % N) in dcos: continue
                yield from rec(c + 1, ecos | {cos(e)}, dcos | {cos((a - e) % N)}, acc + [(a, e)])
        yield from rec(0, set(), set(), [])
    else:
        k = (N - 1) // 2
        def rec(used, diffs, acc):
            if len(acc) == k:
                yield tuple(sorted(acc)); return
            e = min(set(nz) - used)
            for y in nz:
                if y in used or y == e: continue
                d = (y - e) % N
                if d in diffs or (-d) % N in diffs: continue
                yield from rec(used | {e, y}, diffs | {d, (-d) % N}, acc + [tuple(sorted((e, y)))])
        yield from rec(set(), set(), [])

images = {'A': ab_images, 'B2': ab_images, 'B1': b1_images, 'T': t_images}[case]
fixf = {'A': ab_fix, 'B2': ab_fix, 'B1': b1_fix, 'T': t_fix}[case]
if case == 'T':
    k = (N - 1) // 2; mult = math.factorial(k) * 2 ** k
else:
    C = V // 3 - 1; mult = math.factorial(C) * 3 ** C

def line(i, w, f):
    return f"{i} {w} {len(f)} " + " ".join(f"{a} {b} {v}" for a, b, v in f) + "\n"

if not allrows:
    nred = 0; ncls = 0; tot = 0
    with open(out, 'w') as fo, open(out + '.map', 'w') as fm:
        for S in reduced_sets():
            nred += 1
            I = images(S)
            assert S in I
            if min(I) != S: continue
            w = len(I) * mult
            fo.write(line(ncls, w, fixf(S))); fm.write(f"{ncls} {S}\n"); ncls += 1; tot += w
    print(f"case={case} N={N} m={m} reduced_sets={nred} classes={ncls} total_weight={tot} (=reduced*mult: {nred*mult})")
else:
    # every raw normalised first row, mapped to its class key
    rows = []
    if case in ('A', 'B2'):
        C = V // 3 - 1
        for seq in itertools.product(range(N), repeat=2 * C):
            vals = []
            for c in range(C): vals += ab_triple(seq[2 * c], seq[2 * c + 1])
            if 0 in vals or len(set(vals)) != 3 * C: continue
            S = tuple(sorted(rotc(ab_triple(seq[2 * c], seq[2 * c + 1])) for c in range(C)))
            f = []
            for c in range(C): f += [(0, 3 * c + 4, seq[2 * c]), (0, 3 * c + 5, seq[2 * c + 1])]
            rows.append((f, min(images(S))))
    elif case == 'B1':
        C = V // 3 - 1
        for seq in itertools.product(range(N), repeat=2 * C):
            P = [(seq[2 * c], seq[2 * c + 1]) for c in range(C)]
            if not b1_valid(P): continue
            S = tuple(sorted(b1_pair(a, e) for a, e in P))
            rows.append((b1_fix(P), min(images(S))))
    else:
        k = (N - 1) // 2
        for seq in itertools.product(range(N), repeat=2 * k):
            P = [(seq[2 * q], seq[2 * q + 1]) for q in range(k)]
            vals = list(seq)
            if 0 in vals or len(set(vals)) != 2 * k: continue
            ds = [(x - y) % N for x, y in P] + [(y - x) % N for x, y in P]
            if len(set(ds)) != 2 * k: continue
            S = tuple(sorted(tuple(sorted(p)) for p in P))
            rows.append((t_fix(P), min(images(S))))
    with open(out, 'w') as fo, open(out + '.map', 'w') as fm:
        for i, (f, key) in enumerate(rows):
            fo.write(line(i, 1, f)); fm.write(f"{i} {key}\n")
    print(f"case={case} N={N} m={m} raw_rows={len(rows)} distinct_classes={len(set(k for f,k in rows))}")
