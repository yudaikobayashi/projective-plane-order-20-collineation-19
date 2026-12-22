# All automorphisms (row perm p, col perm q with A[p[u]][q[v]] = A[u][v]) of a square matrix A, by backtracking on rows.
# Lists those of order 3 with exactly 7 fixed rows and 7 fixed columns.
import sys, json
from collections import Counter
A=json.load(open(sys.argv[1]))[int(sys.argv[2])]
N=len(A)
rowkey=[tuple(sorted(r)) for r in A]
auts=[]
def colsig(rows): return [tuple(A[r][v] for r in rows) for v in range(N)]
def rec(p):
    k=len(p)
    if k==N:
        # columns: match signatures
        src=colsig(range(N)); dst=colsig(p)
        # q[v] = column v' with dst[v'] == src[v]; must be bijection; duplicates -> multiple (count)
        d={}
        for v in range(N): d.setdefault(dst[v],[]).append(v)
        if any(len(x)>1 for x in d.values()): print('duplicate columns: several q for one p')
        q=[d[src[v]][0] for v in range(N)]
        auts.append((tuple(p),tuple(q))); return
    for r in range(N):
        if r in p or rowkey[r]!=rowkey[k]: continue
        p2=p+[r]
        if Counter(colsig(range(k+1)))!=Counter(colsig(p2)): continue
        rec(p2)
rec([])
print('|Aut| =',len(auts))
def order(p):
    x=list(range(N)); o=0
    while True:
        x=[p[i] for i in x]; o+=1
        if x==list(range(N)): return o
good=[]
for p,q in auts:
    if order(p)==3 and sum(p[i]==i for i in range(N))==7 and sum(q[i]==i for i in range(N))==7:
        good.append((p,q))
print('order 3 with 7 fixed rows and 7 fixed cols:',len(good))
for p,q in good: print(' fixed rows',[i for i in range(N) if p[i]==i],'fixed cols',[i for i in range(N) if q[i]==i])
