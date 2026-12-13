import sys
from ortools.sat.python import cp_model
from scipy.optimize import brentq
W=int(sys.argv[1]); k=int(sys.argv[2]); seconds=float(sys.argv[3])
P=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
b=brentq(lambda x:sum(a*x**j for j,a in enumerate(P)),1.01,1.3)
v=[[int(i==j) for i in range(10)] for j in range(10)]
for j in range(10,W+1):
 v.append([-sum(P[l]*v[j-10+l][i] for l in range(10)) for i in range(10)])
m=cp_model.CpModel()
pos=[[m.new_bool_var('') for j in range(W)] for r in range(k)]
neg=[[m.new_bool_var('') for j in range(W)] for r in range(k)]
for j in range(W):
 m.add_at_most_one([u[r][j] for u in (pos,neg) for r in range(k)])
for r in range(k):
 for i in range(10):
  m.add(sum(v[j+1][i]*(pos[r][j]-neg[r][j]) for j in range(W)) == (i==0))
 for j in range(W):
  if r:
   m.add(pos[r][j]+neg[r][j] <= sum(pos[r-1][:j])+sum(neg[r-1][:j]))
s=cp_model.CpSolver()
s.parameters.max_time_in_seconds=seconds
s.parameters.num_search_workers=4
status=s.solve(m)
print(k,W,s.status_name(status),flush=True)
if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
 for r in range(k):
  row=[(j+1)*(s.value(pos[r][j])-s.value(neg[r][j])) for j in range(W)]
  print([i for i in row if i],flush=True)
