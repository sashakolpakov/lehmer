from itertools import combinations
from random import Random
from math import ceil, sqrt
random=Random(36)
def test(A):
 k=len(A); n=len({(a,d,b+c) for a,b in A for c,d in A}); r=n/k
 if r>=k: return
 b=r+1e-4
 S=sorted(x+b*y for x,y in A)
 gaps=[v-u for u,v in zip(S,S[1:])]
 if max(gaps)*(b-1)<S[-1]-S[0]:
  print('strict counterexample',list(A),n,k,r,b,max(gaps),(S[-1]-S[0])/(b-1),flush=True);quit()
for m in [2,3]:
 for k in range(3,(m+1)**2):
  for A in combinations([(i,j) for i in range(m+1) for j in range(m+1)],k):test(A)
 print('exhausted',m,flush=True)
for _ in range(300000):
 m=random.choice(range(2,9)); n=random.choice(range(2,9)); d=random.choice(range(2,min((m+1)*(n+1),20)))
 A=random.sample([(i,j) for i in range(m+1) for j in range(n+1)],d)
 test(A)
print('none found',flush=True)
