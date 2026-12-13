from ortools.sat.python import cp_model
import sys
P=[1,1,0,-1,-1,-1,-1,-1,0,1]
def advance(v):
    return [-(v[-1]*P[0])]+[v[i-1]-v[-1]*P[i] for i in range(1,10)]
def retreat(v):
    t=-v[0]
    return [v[i]+t*P[i] for i in range(1,10)]+[t]
k=11
v=[1]+[0]*9
target=v[:]
for _ in range(k): target=retreat(target)
for width in map(int,sys.argv[1:]):
    powers=[v]
    for i in range(width-1): powers.append(advance(powers[-1]))
    model=cp_model.CpModel(); a=[model.new_int_var(-1,1,f'd{i}') for i in range(width)]
    for j in range(10): model.add(sum(row[j]*x for row,x in zip(powers,a))==target[j])
    q=1/1.17628081826
    for t in range(width):
        if (1-q**width)/(1-q)-q**t < q**(-k)-1e-5: model.add(a[t]==1)
    solver=cp_model.CpSolver(); solver.parameters.num_search_workers=4; solver.parameters.max_time_in_seconds=7
    outcome=solver.solve(model)
    print(width,solver.status_name(outcome),flush=True)
    if outcome in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        ds=[solver.value(x) for x in a]
        print(ds,flush=True)
        assert all(sum(row[j]*x for row,x in zip(powers,ds))==target[j] for j in range(10))
        break
