from ortools.sat.python import cp_model
from itertools import product
import sys
P=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
d=10

def shift(v):
 return tuple((v[i-1] if i else 0)-P[i]*v[-1] for i in range(d))
def unshift(v):
 return tuple((v[i+1] if i+1<d else 0)-P[i+1]*v[0] for i in range(d))
one=(1,)+(0,)*(d-1)
powers={0:one}
for i in range(1,150):
 powers[i]=shift(powers[i-1]);powers[-i]=unshift(powers[1-i]);assert shift(powers[-i])==powers[1-i]

def cert(bits,k):
 assert all(sum((2*b-1)*powers[j+1][i] for j,b in enumerate(bits))==k*one[i] for i in range(d))
 return ''.join(map(str,bits))

def query(n,k):
 center=n//2
 vals=[powers[i-center] for i in range(1,n+1)];target=[sum(v[i] for v in vals)+k*powers[-center][i] for i in range(d)]
 assert all(c%2==0 for c in target)
 target=[c//2 for c in target]
 if n==30:
  stride=1<<16
  def pack(v):return sum(x*stride**i for i,x in enumerate(v))
  def halves(vs):
   l=[0]
   for v in vs:l+=[x+pack(v) for x in l]
   return l
  m=n//2; l=dict((z,i) for i,z in enumerate(halves(vals[:m])))
  for j,q in enumerate(halves(vals[m:])):
   if (a:=l.get(pack(target)-q)) is not None:
    both=a+(j<<m); bits=[both>>i&1 for i in range(n)]; print(n,k,cert(bits,k),flush=True);return
  print(n,k,'no MITM',flush=True);return
 m=cp_model.CpModel(); B=[m.new_bool_var(f'b{i}') for i in range(n)]
 for i in range(d):m.add(sum(b*v[i] for v,b in zip(vals,B))==target[i]);
 # |sum_{i>j} +-r^i| <= r^(j+1)/(1-r) forces leading signs at large positive target.
 r=1/1.1762808182599175
 for i in range(n):
  if sum(r**j for j in range(1,n+1))-2*r**(i+1)<k-1e-7:m.add(B[i]==1)
 solver=cp_model.CpSolver();solver.parameters.max_time_in_seconds=8;solver.parameters.num_search_workers=4
 res=solver.solve(m);print(n,k,solver.status_name(res),cert([solver.value(b) for b in B],k) if res in (cp_model.OPTIMAL,cp_model.FEASIBLE) else '',flush=True)

for n in map(int,sys.argv[1:]):
 for k in (5,3,1):query(n,k)
