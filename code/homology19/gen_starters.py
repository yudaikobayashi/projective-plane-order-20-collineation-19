# gen_starters.py N : classes of starters of Z_N (N odd) under the units; row 1 of the involution case.
# output: id orbit_size cells   (cells: 1 2p-1 x_p  1 2p y_p for p = 2..(N+1)/2;  orbit_size = #starters in class * P! * 2^P, P = (N-1)/2)
import sys, math
N=int(sys.argv[1]); P=(N-1)//2
units=[u for u in range(1,N) if math.gcd(u,N)==1]
st=[]
def rec(used,dif,cur):
    if len(cur)==P: st.append(frozenset(cur)); return
    x=min(v for v in range(1,N) if v not in used)
    for y in range(x+1,N):
        if y in used: continue
        d=min((y-x)%N,(x-y)%N)
        if d in dif: continue
        rec(used|{x,y},dif|{d},cur+[(x,y)])
rec(frozenset(),frozenset(),[])
stset=set(st); seen=set(); classes=[]
for s in st:
    if s in seen: continue
    orb=set(frozenset((min(u*x%N,u*y%N),max(u*x%N,u*y%N)) for x,y in s) for u in units)
    assert orb<=stset; seen|=orb; classes.append((sorted(min(orb,key=sorted)),len(orb)))
f=math.factorial(P)*2**P; tot=0
for idx,(s,sz) in enumerate(sorted(classes)):
    cells=[]
    for p,(x,y) in enumerate(s,start=2): cells+=[(1,2*p-1,x),(1,2*p,y)]
    print(idx,sz*f,' '.join(f"{i} {k} {x}" for i,k,x in cells)); tot+=sz*f
print(f"# N={N}: starters {len(st)}, classes {len(classes)}, raw rows {tot}",file=sys.stderr)
