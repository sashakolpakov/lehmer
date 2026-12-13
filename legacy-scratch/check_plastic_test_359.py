from sympy import primerange
from itertools import product
from collections import defaultdict
from fractions import Fraction
from contextlib import redirect_stdout
from io import StringIO
with redirect_stdout(StringIO()):from plastic_state_359 import E,live
def plus(v,w):return tuple(a+b for a,b in zip(v,w))
# q^3=1-q²; multiply reduced coordinates by q.
def shift(v):a,b,c=v;return (c,a,b-c)
nmax=18
v=(1,0,0);a=(0,0,0)
reads=[(0,0,0)]
paths={(1,0,0):{0}}
accepted=[]
for n in range(1,nmax+1):
 reads+= [plus(v,w) for w in reads];v=shift(v)
 new=defaultdict(set)
 for st,words in paths.items():
  for b,nxt in E[st].items():
   if nxt in live:new[nxt].update(w+(b<<(n-1)) for w in words)
 paths=new
 exact={i for i,vv in enumerate(reads) if vv==(1,0,0)}
 assert exact==paths[(0,0,0)]
 accepted.append(exact)
tests=0
for p in primerange(3,146):
 for y in range(1,p):
  if (y+pow(y,5,p)-1)%p==0:continue
  for n in range(8,15):
   m=(n-5)//3
   P=[pow(y,i,p) for i in range(n)]
   def read(w):return sum(vv for i,vv in enumerate(P) if w>>i&1)%p
   B={read(w) for w in accepted[n-1]};K={0}
   for vv in P:K |= {(x+vv)%p for x in K}
   assert len(B)**3*128>=len(K)
   tests+=1
print("masks classified independently",sum(2**n for n in range(1,nmax+1)),"fixed-fiber size at width 18",len(accepted[-1]),"prime cases",tests)
