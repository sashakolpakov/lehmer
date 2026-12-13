from math import comb,exp
from fractions import Fraction
from itertools import chain,combinations,product

count=0
for k in range(1,66):
 for m in range(k//2+1):
  num=[1]
  for _ in range(m):
   a=[0]*(len(num)+2)
   for j,v in enumerate(num):
    for h in range(3):a[j+h]+=v
   num=a
  for _ in range(k-2*m):
   a=[0]*(len(num)+1)
   for j,v in enumerate(num):
    a[j]+=v; a[j+1]+=v
   num=a
  for w in range(k+1):
   assert Fraction(num[w],comb(k,w))<=exp(-m*min(w,k-w)/(100*k))
   count+=1
print('exact mixed-pair moments checked:',count)
from collections import Counter
from random import Random
rng=Random(359)
count=0
for n in range(2,12):
 for p0 in (7,11,17,29,101):
  for _ in range(8):
   y=rng.randrange(2,p0)
   v=[pow(y,i,p0) for i in range(n)]
   cuts=[0]+[i for i in range(1,n) if rng.random()<0.25]+[n]
   weights=[rng.randrange(b-a+1) for a,b in zip(cuts,cuts[1:])]
   H=sum(min(w,b-a-w) for a,b,w in zip(cuts,cuts[1:],weights))
   words=product(range(2),repeat=n)
   S=set()
   A=Counter()
   for bits in words:
    val=sum(e*x for e,x in zip(bits,v))%p0
    S.add(val)
    if all(sum(bits[a:b])==w for a,b,w in zip(cuts,cuts[1:],weights)):
     A[val]+=1
   assert len(A)**(2*n-1)>=len(S)**H
   for k in range(n,-1,-1):
    if (1<<k)>p0:continue
    def indep(seq):
     B={0}
     for i in seq:
      C={(x+v[i])%p0 for x in B}
      if B&C:return False
      B|=C
     return True
    if any(indep(seq) for seq in combinations(range(n),k)):break
   cf=Fraction(sum(h**2 for h in A.values()),sum(A.values())**2)
   assert cf<=exp(-k*H/(600*n))
   count+=1
print('exact full prime conditional endpoint distributions checked:',count)
