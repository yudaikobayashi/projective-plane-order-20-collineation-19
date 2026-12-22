# control: PG(2,q), q even.  Homology group H = Z_{q-1} with centre P=(0,0,1), axis L: z=0.
# Build W (rows = points A_i of L / line pencils, columns = lines P A_k), normalise row 0 and column 0 to 0,
# check: (1) W symmetric, (2) the map Q_{k,h} <-> line(k,-h), A_k <-> PA_k, P <-> L is a polarity,
# (3) the colour classes f_x are fixed-point-free involutions, {f_x f_{x+d}} sharply transitive,
# (4) every colour-preserving vertex permutation (automorphism of the coloured 1-factorisation) is an involution or 1.
import sys, itertools
def gf(q):
    prim = {4:0b111, 8:0b1011, 16:0b10011, 32:0b100101}[q]
    m = q.bit_length()-1
    exp=[1]*(2*q); 
    x=1
    for i in range(q-1):
        exp[i]=x; x<<=1
        if x>>m: x^=prim
    for i in range(q-1,2*q): exp[i]=exp[i-(q-1)]
    log={exp[i]:i for i in range(q-1)}
    mul=lambda a,b: 0 if a==0 or b==0 else exp[log[a]+log[b]]
    return exp,log,mul
def run(q):
    exp,log,mul=gf(q); N=q-1
    # points of L: A_i = (1,i,0), i in F_q ; A_inf = (0,1,0).  index: 0..q-1 -> i, q -> inf
    idx=list(range(q))+['inf']
    def A(i): return (0,1,0) if i=='inf' else (1,i,0)
    # Q_{k,h}: point on P A_k : A_k + g^h P = (a,b,g^h)
    def Q(k,h): a=A(k); return (a[0],a[1],exp[h%N])
    # line through A_i and a point X: all points; represent line by coefficient vector (u,v,w) with ux+vy+wz=0
    def line_through(p,r):
        u=mul(p[1],r[2])^mul(p[2],r[1]); v=mul(p[2],r[0])^mul(p[0],r[2]); w=mul(p[0],r[1])^mul(p[1],r[0])
        # normalise
        for c in (u,v,w):
            if c: inv=exp[(N-log[c])%N]; break
        return (mul(u,inv),mul(v,inv),mul(w,inv))
    def on(pt,l): return (mul(pt[0],l[0])^mul(pt[1],l[1])^mul(pt[2],l[2]))==0
    n=q+1
    # base line of pencil at A_i: line(i,0) through A_i and Q(k0,0) where k0 = first index != i ; line(i,r) = psi^r line(i,0)
    # psi: (x,y,z)->(x,y,g z): line (u,v,w) -> (u,v,w g^{-1})
    def psi_line(l,r):
        u,v,w=l; w2=mul(w,exp[(-r)%N]); return line_through_norm((u,v,w2))
    def line_through_norm(l):
        for c in l:
            if c: inv=exp[(N-log[c])%N]; break
        return tuple(mul(x,inv) for x in l)
    base={}
    for a,i in enumerate(idx):
        k0=idx[0] if a!=0 else idx[1]
        base[a]=line_through(A(i),Q(k0,0))
    W=[[None]*n for _ in range(n)]
    for a,i in enumerate(idx):
        for b,k in enumerate(idx):
            if a==b: continue
            # W[a][b] = h with Q(k,h) on line(i,0)
            for h in range(N):
                if on(Q(k,h),base[a]): W[a][b]=h; break
            assert W[a][b] is not None
    # normalise: column 0 zero (shift rows a>=1), then row 0 zero (shift columns b>=1)
    for a in range(1,n):
        s=W[a][0]
        for b in range(n):
            if b!=a: W[a][b]=(W[a][b]-s)%N
    for b in range(1,n):
        s=W[0][b]
        for a in range(n):
            if a!=b: W[a][b]=(W[a][b]-s)%N
    sym=all(W[a][b]==W[b][a] for a in range(n) for b in range(n) if a!=b)
    # difference property
    dp=all(sorted((W[a][k]-W[b][k])%N for k in range(n) if k not in (a,b))==list(range(N)) for a in range(n) for b in range(a))
    # 1-factorisation on vertices 1..q
    V=list(range(1,n))
    f={x:{} for x in range(N)}
    for a in V:
        for b in V:
            if a!=b: f[W[a][b]][a]=b
    inv_ok=all(len(f[x])==q and all(f[x][f[x][a]]==a for a in V) for x in range(N))
    sharp=all(sorted(f[x][f[(x+d)%N][a]] for x in range(N))==sorted(v for v in V if v!=a) for d in range(1,N) for a in V)
    # colour-preserving automorphisms: g determined by image of vertex 1 (semiregular): g(f_x(1)) = f_x(g(1))
    auts=[]
    for t in V:
        g={1:t}; ok=True
        for x in range(N): g[f[x][1]]=f[x][t]
        if len(set(g.values()))!=q: continue
        if all(W[g[a]][g[b]]==W[a][b] for a in V for b in V if a!=b): auts.append(g)
    invol=all(all(g[g[a]]==a for a in V) for g in auts)
    # each non-trivial automorphism equals some f_x ?
    central=all(any(all(g[a]==f[x][a] for a in V) for x in range(N)) for g in auts if g[1]!=1)
    print(f"q={q}: symmetric={sym} diffprop={dp} f_x involutions={inv_ok} sharply transitive={sharp} #colour-automorphisms={len(auts)} all involutions={invol} each = some f_x: {central}")
for q in (4,8,16,32): run(q)
