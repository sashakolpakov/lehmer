from collections import Counter
from fractions import Fraction
from itertools import product
from math import cos,pi,sin
from random import Random

def conv(c,d,fn):
    z=Counter()
    for a,na in c.items():
        for b,nb in d.items(): z[fn(a,b)]+=na*nb
    return z
rng=Random(359359)
cases=0
for q in [2,3,4,5]:
 for d in [1,2]:
  Q=q**d
  elems=list(product(range(q),repeat=d))
  h={u:i for i,u in enumerate(elems)}
  T=[[h[tuple((a+b)%q for a,b in zip(elems[i],elems[j]))] for j in range(Q)] for i in range(Q)]
  p0=29
  for k in [2,4,6]:
   for _ in range(5):
    units=[(rng.randrange(Q),rng.randrange(p0)) for _ in range(k)]
    law=Counter({(0,0):1})
    ret=Counter({0:1})
    for a,v in units:
     law=conv(law,Counter([(0,0),(a,v)]),lambda x,y:(T[x[0]][y[0]],(x[1]+y[1])%p0))
     step=Counter({0:4*q*q-2})
     step[v*q%p0]+=1
     step[-v*q%p0]+=1
     ret=conv(ret,step,lambda x,y:(x+y)%p0)
    for _ in range(2):
     b=Counter((i,rng.randrange(p0)) for i in range(Q))
     law=conv(law,b,lambda x,y:(T[x[0]][y[0]],(x[1]+y[1])%p0))
    for r in range(Q):
     c=[law[r,x] for x in range(p0)]
     collision=Fraction(sum(x*x for x in c),sum(c)**2)
     assert collision<=Fraction(ret[0],(4*q*q)**k)
     cases+=1
print('checksum profiles with exact conditional-collision comparison:',cases)
# Fair conditional comparison with Fourier correction factors, identical mixed checksum bases over F3.
cases=0
for m in [1,2,3,4]:
 for width in [1,2,3,4]:
  for _ in range(20):
   p0=41
   free=[(rng.randrange(3),rng.randrange(p0)) for _ in range(m)]
   reservoirs=[[(rng.randrange(1,3),rng.randrange(p0)) for _ in range(width)] for z in range(2)]
   def add(u,v):return ((u[0]+v[0])%3,(u[1]+v[1])%p0)
   def law(uv):
    out=Counter({(0,0):1})
    for a,v in uv:out=conv(out,Counter([(0,0),(a,v)]),add)
    return out
   e=[]
   for B in reservoirs:
    c=law(B)
    e.append(3*sum(sum(v for (u,x),v in c.items() if u==j)**2 for j in range(3))/(4**width)-1)
   assert abs(e[0]-2*4**(-width))<1e-10 and e[0]==e[1]
   D=(1+e[0])/(1-e[0])
   f=law(free+reservoirs[0]+reservoirs[1])
   ret=Counter({0:1})
   for a,v in free:
    step=Counter({0:34})
    step[3*v%p0]+=1
    step[-3*v%p0]+=1
    ret=conv(ret,step,lambda x,y:(x+y)%p0)
   for r in range(3):
    c=[f[r,x] for x in range(p0)]
    assert sum(x*x for x in c)/(sum(c)**2) <=D*D*ret[0]/(36**m)+1e-13
    cases+=1
print('actual fair conditional profiles:',cases)
