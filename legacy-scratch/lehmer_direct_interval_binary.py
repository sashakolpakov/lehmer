from itertools import combinations_with_replacement
from random import Random
from fractions import Fraction
from math import gcd
seed=Random(113)
def test(G):
 A={(0,0)}
 for x,y in G:A|={(r+x,s+y) for r,s in A}
 k=len(A)
 if k<3:return
 n=len({(a,d,b+c) for a,b in A for c,d in A});rat=n/k
 if rat>=k:return
 b=rat+1e-5
 S=sorted(r+b*s for r,s in A)
 mx=max(v-u for u,v in zip(S,S[1:]))
 if mx*(b-1)<S[-1]-S[0]:
  print('binary subset-sum interval counterexample',G,k,n,rat,b,mx,(S[-1]-S[0])/(b-1),flush=True);quit()
for m in [1,2,3]:
 opts=[(i,j) for i in range(-m,m+1) for j in range(1,m+1)]+[(i,0) for i in range(1,m+1)]
 for d in (2,3,4,5):
  if m==3 and d>=5:continue
  for G in combinations_with_replacement(opts,d):test(G)
  print('done',m,d,flush=True)
for _ in range(200000):
 k=seed.randrange(3,9); G=[(seed.randrange(-6,7),seed.randrange(7)) for i in range(k)]
 test(G)
