import math
from collections import defaultdict
import sys
def count(k,m):
  states={(k,k+1):1}
  for i in range(m):
    nxt=defaultdict(int)
    for (a,b),v in states.items():
      for s in range(1+int(a>=k)+0):
        for c in range(1+int(b>=k)):
          if not 0<=s-c+int(b in (1,k))<=1: continue
          an=1 if s else min(k,a+1)
          bn=1 if c else min(k+1,b+1)
          nxt[an,bn]+=v
    states=nxt
  return sum(states.values()),len(states)
for k in (2,3,6,12,24):
 v,d=count(k,200)
 print(k,d,math.log2(v)/(200+k+1),math.log2(v)/200,flush=True)
k=12; n=1200; v,d=count(k,n); print(k,d,n,math.log2(v)/(n+k+1),math.log2(v)/n, flush=True)
