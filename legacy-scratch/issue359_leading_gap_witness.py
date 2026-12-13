from ortools.sat.python import cp_model
from time import monotonic
import sys
P=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
for N in map(int,sys.argv[1:]):
    model=cp_model.CpModel()
    qs=[model.new_int_var(-8,8,f'q{i}') for i in range(N-10)]
    ds=[]
    for i in range(N):
        lo=0 if i>=N-11 else -1
        hi=1
        if i==N-1: lo=hi=1
        if i==N-12: lo=hi=-1
        d=model.new_int_var(lo,hi,f'd{i}')
        model.add(d==sum(P[j]*qs[i-j] for j in range(11) if 0<=i-j<len(qs)))
        ds.append(d)
    basis=[[int(i==j) for j in range(10)] for i in range(10)]
    for i in range(10,N):
        basis.append([v - P[j]*basis[-1][-1] for j,v in enumerate([0]+basis[-1][:-1])])
    for j in range(10):model.add(sum(row[j]*d for row,d in zip(basis,ds))==0)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=4
    solver.parameters.num_workers=4
    status=solver.solve(model)
    print(N,solver.status_name(status),flush=True)
    if status in [cp_model.FEASIBLE,cp_model.OPTIMAL]:
        print('plus',[i for i,d in enumerate(ds) if solver.value(d)==1],'minus',[i for i,d in enumerate(ds) if solver.value(d)==-1], 'q',[solver.value(q) for q in qs],flush=True)
        break
