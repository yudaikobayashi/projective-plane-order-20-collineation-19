# Row-side problem (paper eq. (row)) for a Frobenius group E x| Z3, E = Z_N cyclic (N = n-1 prime), type A7.
# Unknowns: for each rho-fixed row u (7 rows): alpha-invariant cells K_uv (v fixed column), cells K_ug (g general column cycle),
# and one element x_u (pencil cycle).  Condition: for u<=u', sum_v K_uv K_u'v^(-1) + sum_g Tr(K_ug K_u'g^(-1)) + Tr(x_u - x_u') = n*delta + E.
# DFS cell by cell with difference bitmaps. Symmetry breaking: translation per cycle (first nonempty cell of each cycle contains 0), optional.
# usage: python rowside.py N alpha Afile index [maxsol] [T]   (T = use transpose)
import sys, json, itertools, time
N=int(sys.argv[1]); al=int(sys.argv[2]); A=json.load(open(sys.argv[3]))[int(sys.argv[4])]
maxsol=int(sys.argv[5]) if len(sys.argv)>5 else 1
if len(sys.argv)>6 and sys.argv[6]=='T': A=[list(r) for r in zip(*A)]
n=N+1
assert pow(al,3,N)==1 and al%N!=1
F=7; ncyc=(N-F)//3
sizes=[[A[u][v] for v in range(F)]+[A[u][F+3*g] for g in range(ncyc)]+[1] for u in range(F)]
for u in range(F):
    for g in range(ncyc): assert A[u][F+3*g]==A[u][F+3*g+1]==A[u][F+3*g+2]
ncol=F+ncyc+1
orbs=[]; seen=set()
for e in range(1,N):
    if e not in seen:
        o=(e,e*al%N,e*al*al%N); seen.update(o); orbs.append(o)
def inv_sets(s):
    # alpha-invariant subsets of size s
    k,z=divmod(s,3)
    if z==2: return []
    res=[]
    for c in itertools.combinations(orbs,k):
        t=tuple(sorted(sum(c,())+((0,) if z else ())))
        res.append(t)
    return res
def choices(col,s,first):
    if col<F: return inv_sets(s)
    if s==0: return [()]
    if first:  # translation normal form: contains 0
        return [(0,)+c for c in itertools.combinations(range(1,N),s-1)]
    return list(itertools.combinations(range(N),s))
def diffmask(Ka,Kb,col,same):
    # returns (ok, mask) of differences a-b; for cycle columns include alpha-images
    m=0
    for a in Ka:
        for b in Kb:
            if same and a==b: continue
            d=(a-b)%N
            ds=(d,) if col<F else (d,d*al%N,d*al*al%N)
            for x in ds:
                if m>>x&1: return None
                m|=1<<x
    return m
K=[[None]*ncol for _ in range(F)]
cover=[[0]*F for _ in range(F)]
nodes=0; sols=0; t0=time.time()
order=[(u,c) for u in range(F) for c in range(ncol)]
def rec(i):
    global nodes,sols
    if i==len(order):
        sols+=1
        full=(1<<N)-1
        for u in range(F):
            assert cover[u][u]==full-1, (u,bin(cover[u][u]))
            for w in range(u): assert cover[w][u]==full
        if sols<=3: print('SOLUTION',K,flush=True)
        return sols>=maxsol
    u,c=order[i]; s=sizes[u][c]
    first = c>=F and all(sizes[w][c]==0 for w in range(u))
    for ch in choices(c,s,first):
        nodes+=1
        ms=diffmask(ch,ch,c,True)
        if ms is None or ms&cover[u][u]: continue
        ok=True; ml=[]
        for w in range(u):
            m=diffmask(K[w][c],ch,c,False)
            if m is None or m&cover[w][u]: ok=False;break
            ml.append(m)
        if not ok: continue
        cover[u][u]|=ms
        for w in range(u): cover[w][u]|=ml[w]
        K[u][c]=ch
        if rec(i+1): return True
        cover[u][u]^=ms
        for w in range(u): cover[w][u]^=ml[w]
        K[u][c]=None
    return False
rec(0)
print('N',N,'alpha',al,'file',sys.argv[3],sys.argv[4],'T' if len(sys.argv)>6 else '','nodes',nodes,'sols',sols,'(cap %d)'%maxsol,'time %.1f'%(time.time()-t0))
print('RESULT','solution found' if sols else 'contradiction (no solution)')
