from itertools import product
from random import Random
from math import log
rng=Random(179)
cases=0
for dim in (1,2):
 for m in (2,3,5,8):
  tor=list(product(range(m),repeat=dim))
  residues=list(product(range(3),repeat=dim))
  def add(x,y,b):return tuple((a+c)%b for a,c in zip(x,y))
  def plus(X,Y,b):return {add(x,y,b) for x in X for y in Y}
  uni=lambda: [(rng.choice((-1,1)),)] if dim==1 else rng.choice([[(1,0),(0,1)],[(1,1),(0,1)],[(1,-1),(1,0)],[(0,1),(-1,1)]])
  for it in range(4):
   bases=[uni() for _ in range(3)]
   V=bases[0]+bases[1]+bases[1]+bases[2]+bases[2]
   G={(0,)*dim}
   for v in V:G |= {add(x,v,m*3) for x in G}
   for r in residues:
    D={tuple((a-c)//3 for a,c in zip(v,r)) for v in G if all((a-c)%3==0 for a,c in zip(v,r))}
    for _ in range(8):
     X=set(rng.sample(tor,rng.randrange(1,len(tor)+1)))
     s=len(X)**(1/dim)
     lhs=len(plus(X,D,m))**(1/dim)
     assert lhs+1e-10>=s*(1 + 1/s-1/m)**(1/3)
     cases+=1
print('prescribed-fiber torus growth tests:',cases)
