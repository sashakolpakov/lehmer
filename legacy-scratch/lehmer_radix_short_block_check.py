from collections import Counter
from itertools import product, islice
from math import ceil,log
from sympy import Poly, symbols, nroots, primerange, resultant

X=symbols('X')
polys=[X**2-X-1,X**3-X-1,X**4-X**2-1,X**4-X**3-X**2-X+1,X**6-X**5-X**4-X**3-X**2-X+1,X**10+X**9-X**7-X**6-X**5-X**4-X**3+X+1]
ctr=Counter()
for px in polys:
 pz=Poly(px,X); d=pz.degree()
 assert pz.is_irreducible
 roots=[abs(complex(z)) for z in nroots(px,maxsteps=150)]
 H=sum(log(r) for r in roots if r>1.0000001)
 cost=-sum(log(1-min(r,1/r)) for r in roots if abs(r-1)>1e-7); unit=sum(abs(r-1)<1e-7 for r in roots)
 coeff=[int(c) for c in reversed(pz.all_coeffs())][:-1]
 one=(1,)+(0,)*(d-1); zero=(0,)*d
 def mulT(v): return tuple((v[i-1] if i else 0)-v[-1]*coeff[i] for i in range(d))
 def add(a,b): return tuple(x+y for x,y in zip(a,b))
 def sub(a,b): return tuple(x-y for x,y in zip(a,b))
 def shift(v,u):
  for _ in range(u): v=mulT(v)
  return v
 def ev(v,y,p):
  b=0
  for c in reversed(v): b=(b*y+c)%p
  return b
 def vals(items): return {sumset for sumset in items}
 if pz.is_reciprocal if hasattr(pz,'is_reciprocal') else False: pass
 pairs=[(int(p),y) for p in list(primerange(5,151)) for y in range(1,p) if int(px.subs(X,y))%p==0]
 for n in range(2,5):
  g=ceil((cost+unit*log(n))/H)+2; B=n+g
  ws=[one]
  for i in range(1,n): ws.append(mulT(ws[-1]))
  A={zero}
  for v in ws: A=A|{add(s,v) for s in A}
  D={sub(a,b) for a in A for b in A}
  for k in (2,3):
   if len(D)**k>130000: continue
   C={zero}
   for _ in range(k):
    C={add(shifted,b) for a in C for shifted in [shift(a,B)] for b in A}
   assert len(C)==len(A)**k
   F={zero}
   for _ in range(k):
    F={add(shifted,b) for a in F for shifted in [shift(a,B)] for b in D}
   assert len(F)<=len(D)**k
   target=[s for s in F if s!=zero]
   # Norm-divisibility sample for nonzero distinct block differences and all reducers.
   for v in islice(iter(sorted(target)),0,6):
    Nval=int(resultant(px,sum(v[i]*X**i for i in range(d)),X))
    assert Nval
    for p,y in pairs:
     if ev(v,y,p)==0:
      assert Nval%p==0
      ctr['norm_hit']+=1
    ctr['norms']+=1
   for p,y in pairs:
    counts=Counter(ev(v,y,p) for v in C)
    if len({ev(v,y,p) for v in A})!=len(A):continue
    cf=sum(v*(v-1) for v in counts.values()); ambiguous=sum(v for v in counts.values() if v>1)
    assert ambiguous<=cf
    van=any(ev(v,y,p)==0 for v in target)
    assert van==(cf>0)
    ctr['mod_cases']+=1;ctr['inject_mod']+=not van
   ctr['native_cases']+=1;ctr['tuples']+=len(C);ctr['distinct_diffs']+=len(F)
print(ctr)
