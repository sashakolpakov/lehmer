from flint import fmpz_poly as Z, fmpz_mod_poly_ctx as Mod
from itertools import product
from functools import lru_cache
from math import gcd
from collections import Counter
import random,sys
n=int(sys.argv[1]);k=int(sys.argv[2]);rng=random.Random(613390+n)
layouts=[list(range(n))]+[rng.sample(range(n),n) for _ in range(k-1)]
print('layouts',layouts,flush=True)
X=Z([0,1])
torsions={tuple(map(int,P.coeffs())) for j in range(1,n+1) for P,_ in (X**j-1).factor()[1]}|{(0,1)}
@lru_cache(None)
def pp(g):
 l=[]
 a=3
 while a*a<=g:
  if g%a==0:
   l.append(a)
   while g%a==0:g//=a
  a+=2
 if g>1:l.append(g)
 return l
@lru_cache(None)
def ctx(p):return Mod(p)
counter=Counter()
examples=[]
for word in product([-1,0,1],repeat=n):
 if next((v for v in word if v),0)!=1:continue
 counter['words']+=1
 f=Z(list(word)); gs=[Z([word[i] for i in layout]) for layout in layouts[1:]]
 for P,_ in f.factor()[1]:
  pc=tuple(map(int,P.coeffs()))
  if pc in torsions:continue
  counter['active factors']+=1
  g=0
  for z in gs:
   g=gcd(g,int(P.resultant(z)))
   if g==1:break
  if g==0:
   counter['complex']+=1
   if len(examples)<10:examples.append(('inf',word,pc))
   continue
  while g%2==0:g//=2
  for p in pp(g):
   counter['resultant divisors']+=1
   C=ctx(p);x=C([0,1]); a=C(list(pc))
   for z in gs:a=a.gcd(C([int(t) for t in z.coeffs()]))
   for Q,h in a.factor()[1]:
    if Q==x:continue
    if any(x.pow_mod(j,Q)==1 for j in range(1,n+1)):continue
    counter['surviving modular factors']+=1
    examples.append((p,word,str(Q)))
print(dict(counter));print('maximum surviving characteristic',max((a[0] for a in examples if isinstance(a[0],int)),default=0));print(examples[:15])
