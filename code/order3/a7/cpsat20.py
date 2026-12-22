# Independent check of the n=20 type-A7 problem with the CP-SAT model of the paper (vjoint.py, written from the definitions).
# usage: python cpsat20.py N alpha Afile idx fams(r|c|rc) timelimit
import sys, json
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vjoint as V
print('priority', V.set_idle())
N=int(sys.argv[1]); al=int(sys.argv[2]); A=json.load(open(sys.argv[3]))[int(sys.argv[4])]; fams=tuple(sys.argv[5]); tl=float(sys.argv[6])
n=N+1; Fx=7; nc=(N-Fx)//3
Gr=V.zp(N,al)
F=[[A[u][v] for v in range(Fx)] for u in range(Fx)]
RC=[[A[u][Fx+3*g] for g in range(nc)]+[1] for u in range(Fx)]
CR=[[A[Fx+3*t][f] for t in range(nc)]+[1] for f in range(Fx)]
size,rows,cols=V.lines_of(F,RC,CR)
T=V.all_targets(Gr,size,rows,cols,n)
assert T is not None
m,X=V.build(Gr,size,rows,cols,T,anchor=True,fams=fams)
st,wt,sols,s=V.solve(m,X,time_limit=tl,workers=1)
print('N',N,'alpha',al,'fams',fams,'status',st,'wall %.1f'%wt,'sols',len(sols))
if sols: print('check',V.check(Gr,sols[0],size,rows,cols,T)); print(sols[0])
