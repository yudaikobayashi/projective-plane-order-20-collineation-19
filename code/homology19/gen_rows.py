# gen_rows.py N CASE   (CASE = A, B1, B2;  multiplier m of order 3 mod N for B1, B2 is given as 3rd argument)
# Enumerates the canonical "first rows" of zrho's symmetric form up to the symmetries S1 (permute cycles), S2 (rotate a cycle),
# S3 (multipliers) and S4 (rho <-> rho^-1, case A) / S6 (swap the fixed indices 1, 2, case B1).
# Output: one line per class:  id orbit_size  i k x  i k x ...   (cells to preset; orbit_size = number of raw gauge-fixed first rows in the class)
import sys, math
N=int(sys.argv[1]); case=sys.argv[2]; m=int(sys.argv[3]) if len(sys.argv)>3 else 1
V=N+2
units=[u for u in range(1,N) if math.gcd(u,N)==1]
if case in('A','B2'):
    C=(V-3)//3
    if case=='A': m=1
    m2=m*m%N
    def diffs(b,g): return ((-m*g)%N, b%N, (g-m*b)%N)
    def rot(b,g): return ((g-m*b)%N, (-m2*b)%N)
    def canon_cycle(b,g):
        best=(b,g)
        x=(b,g)
        for _ in range(2):
            x=rot(*x)
            if x<best: best=x
        return best
    # enumerate canonical rows: b_c minimal in its rotation class (b = min of the three difference values), b_1<...<b_C
    rows=[]
    def rec(c,used,cur,lastb):
        if c==C: rows.append(tuple(cur)); return
        for b in range(lastb+1,N):
            if b in used: continue
            for g in range(N):
                d=diffs(b,g)
                if 0 in d or len(set(d))<3 or any(x in used for x in d): continue
                if min(d)!=b: continue
                rec(c+1,used|set(d),cur+[(b,g)],b)
            # b must be the smallest unused value (all nonzero values are used, and b's are the cycle minima in increasing order)
            break
    rec(0,frozenset(),[],0)
    def canon_row(r): return tuple(sorted(canon_cycle(b,g) for b,g in r))
    rowset=set(rows)
    seen=set(); classes=[]
    for r in rows:
        if r in seen: continue
        orb=set()
        for u in units:
            x=tuple((u*b%N,u*g%N) for b,g in r); orb.add(canon_row(x))
            if case=='A': orb.add(canon_row(tuple((g,b) for b,g in x)))
        assert orb<=rowset, "orbit leaves the canonical set"
        seen|=orb; classes.append((min(orb),len(orb)))
    f=math.factorial(C)*3**C
    tot=0
    for idx,(r,sz) in enumerate(sorted(classes)):
        cells=[]
        for c,(b,g) in enumerate(r,start=1): cells+= [(0,3*c+1,b),(0,3*c+2,g)]
        print(idx, sz*f, ' '.join(f"{i} {k} {x}" for i,k,x in cells)); tot+=sz*f
    print(f"# N={N} case={case} m={m}: canonical rows {len(rows)}, classes {len(classes)}, raw rows {tot}", file=sys.stderr)
else:
    C=(V-3)//3
    # cosets of <m>
    H=[1,m%N,m*m%N]
    reps=sorted(set(min(u*h%N for h in H) for u in range(1,N)))
    assert len(reps)==C and all(math.gcd(u,N)==1 for u in range(1,N)), "N must be prime here"
    cos=lambda y: min(y*h%N for h in H)
    # beta: rep a_j -> e_j ; conditions: cosets of e_j distinct, e_j != a_j, cosets of (a_j - e_j) distinct
    sols=[]
    def rec(j,ue,ud,cur):
        if j==C: sols.append(tuple(cur)); return
        a=reps[j]
        for e in range(1,N):
            if e==a: continue
            ce=cos(e); cd=cos((a-e)%N)
            if ce in ue or cd in ud: continue
            rec(j+1,ue|{ce},ud|{cd},cur+[e])
    rec(0,frozenset(),frozenset(),[])
    solset=set(sols)
    def tofun(t):
        f={}
        for a,e in zip(reps,t):
            for h in H: f[a*h%N]=e*h%N
        return f
    def fromfun(f): return tuple(f[a] for a in reps)
    seen=set(); classes=[]
    for t in sols:
        if t in seen: continue
        f=tofun(t); orb=set()
        for u in units:
            f2={u*y%N:u*f[y]%N for y in f}; orb.add(fromfun(f2))
            f3={f2[y]:y for y in f2}; orb.add(fromfun(f3))
        assert orb<=solset
        seen|=orb; classes.append((min(orb),len(orb)))
    fac=math.factorial(C)*3**C
    tot=0
    for idx,(t,sz) in enumerate(sorted(classes)):
        cells=[]
        for c,(a,e) in enumerate(zip(reps,t),start=1): cells+=[(1,3*c,a),(2,3*c,e)]
        print(idx, sz*fac, ' '.join(f"{i} {k} {x}" for i,k,x in cells)); tot+=sz*fac
    print(f"# N={N} case=B1 m={m}: row-2 candidates {len(sols)}, classes {len(classes)}, raw (row1,row2) {tot}", file=sys.stderr)
