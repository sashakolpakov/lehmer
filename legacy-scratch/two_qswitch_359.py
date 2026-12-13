import sys, sympy as sp
from ortools.sat.python import cp_model
from math import floor
T=sp.Symbol('T')
def attempt(k,n,t):
    P=1-T-T**k
    Q=sp.Poly(P*(T**k-T**(k-1)-1),T).monic()
    ds=Q.degree()
    c=[int(a) for a in reversed(Q.all_coeffs())]
    rem=[1]+[0]*(ds-1)
    V=[]
    for i in range(n):
        V.append(rem)
        v=rem[-1]
        rem=[-c[0]*v]+[rem[j-1]-c[j]*v for j in range(1,ds)]
    M=cp_model.CpModel()
    a=[M.new_bool_var('a%d'%j) for j in range(n)]
    b=[M.new_bool_var('b%d'%j) for j in range(n)]
    M.add(a[0]==1); M.add(a[n-1]==1)
    for j in range(n):
        M.add(a[j]+b[j]<=1)
    for j in range(n-k+1):M.add(sum(a[j:j+k])<=1)
    for j in range(ds): M.add(sum(V[i][j]*(a[i]-b[i]) for i in range(n))==0)
    M.minimize(sum(a))
    S=cp_model.CpSolver();S.parameters.max_time_in_seconds=t;S.parameters.num_search_workers=2
    sol=S.solve(M)
    if sol in [cp_model.FEASIBLE,cp_model.OPTIMAL]:
        print('YES',k,n,[i for i in range(n) if S.value(a[i])],[i for i in range(n) if S.value(b[i])],flush=True);return True
    print('NO?',k,n,S.status_name(sol),flush=True)
    return False
for k,n,t in [(12,i,1) for i in range(25,65)]+[(k,i,.2) for k in range(2,11) for i in range(2*k+1,4*k+6)]:
    if attempt(k,n,t):break
