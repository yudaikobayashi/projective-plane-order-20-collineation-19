import sys, json
A=json.load(open(sys.argv[1]))[int(sys.argv[2])]
if len(sys.argv)>3 and sys.argv[3]=='T': A=[list(r) for r in zip(*A)]
N=len(A); F=7; ncyc=(N-F)//3
for u in range(F):
    print(' '.join(map(str,[A[u][v] for v in range(F)]+[A[u][F+3*g] for g in range(ncyc)])))
