from ortools.sat.python import cp_model
from sympy import Poly,symbols, ZZ
import sys
y=symbols('y')
u=[Poly(2,y),Poly(y,y)]
for i in range(2,6): u.append(u[-1]*Poly(y,y)-u[-2])
f=u[5]+u[4]-u[2]-u[1]-Poly(1,y)
m=int(sys.argv[1])
r=int(sys.argv[2])
for i in range(6,m+1): u.append((u[-1]*Poly(y,y)-u[-2]).rem(f))
basis=[[int(w.nth(d)) for d in range(5)] for w in u[1:]]
M=cp_model.CpModel()
z=[[M.NewBoolVar(f'z{g}_{i}') for i in range(m)] for g in range(r)]
for i in range(m): M.Add(sum(row[i] for row in z)<=1)
for row in z: M.Add(sum(row)>=1)
for g in range(1,r):
 for d in range(5): M.Add(sum(basis[i][d]*(z[g][i]-z[0][i]) for i in range(m))==0)
 M.Add(sum(z[g])==sum(z[0]))
 M.Add(sum((i+1)*z[g][i] for i in range(m))>=sum((i+1)*z[g-1][i] for i in range(m)))
S=cp_model.CpSolver()
S.parameters.max_time_in_seconds=float(sys.argv[3])
S.parameters.num_search_workers=3
status=S.Solve(M)
print(m,r,S.StatusName(status),flush=True)
if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 sets=[[i+1 for i,b in enumerate(row) if S.Value(b)] for row in z]
 print(sets,flush=True)
 print('common coefficients:',[sum(basis[i-1][d] for i in sets[0]) for d in range(5)])
