import sys
from ortools.sat.python import cp_model
a,h,w,secs=map(int,sys.argv[1:])
p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
v=[1]+[0]*9
rems=[]
for i in range(a*w+1):
 if i%a==0:rems.append(v)
 v=[(v[j-1] if j else 0)-v[-1]*p[j] for j in range(10)]
inds=[i for i in range(w+1) if i%5 in (0,h)]
model=cp_model.CpModel(); zs=[model.new_int_var(-1,1,f'z{i}') for i in inds]; model.add(zs[0]==1)
for j in range(10): model.add(sum(x*rems[i][j] for i,x in zip(inds,zs))==0)
s=cp_model.CpSolver();s.parameters.max_time_in_seconds=secs;s.parameters.num_search_workers=2
status=s.solve(model)
print(a,h,w,s.status_name(status),flush=True)
if status in [cp_model.OPTIMAL,cp_model.FEASIBLE]:
 print([(i,s.value(x)) for i,x in zip(inds,zs) if s.value(x)],flush=True)
