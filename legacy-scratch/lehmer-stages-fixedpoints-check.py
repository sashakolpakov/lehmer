from itertools import product
import math, numpy as np
from collections import Counter
from functools import lru_cache

def layered(p,y,n):
  trans=[[ (y*v + (mask>>v&1))%p for v in range(p)] for mask in range(1<<p)]
  arr=np.array(trans,dtype=np.uint8)
  law=[0]*(p+1)
  av=np.arange(p,dtype=np.uint8)
  if n==1: batch=arr
  elif n==2: batch=arr
  else: batch=arr[:,arr] # stacks of pairs
  if n==1: law=np.bincount((arr==av).sum(axis=-1),minlength=p+1).tolist()
  elif n in (2,3):
    for tr in arr:
      a=(tr[batch]==av).sum(axis=-1)
      for j,v in enumerate(np.bincount(a.ravel(),minlength=p+1)):law[j]+=int(v)
  elif n==4:
    for a in arr:
      ba=a[batch]
      for b in arr:
        counts=(b[ba]==av).sum(axis=-1).ravel()
        for j,v in enumerate(np.bincount(counts,minlength=p+1)):law[j]+=int(v)
  return law

def check(p,y,n):
 T=1<<n
 dist=layered(p,y,n); total=sum(dist); assert total==2**(p*n)
 tapes=[]; B0=pow(1-pow(y,n,p),-1,p)
 for i in range(T):
   v=0
   for j in range(n):v=(v*y+((i>>j)&1))%p
   start=v*B0%p; pts=[]; v=start
   for j in range(n):pts.append(v); v=(y*v+(i>>j&1))%p
   assert start==v;tapes.append(pts)
 cc=sum(a*a for a in Counter(v[0] for v in tapes).values())
 M=max(Counter(v[0] for v in tapes).values())/T
 graph=[sum(1<<j for j,v in enumerate(tapes) if any(x==z for x,z in zip(u,v))) for u in tapes]
 @lru_cache(None)
 def indep(mask):
   if mask==0:return [1]
   bit=mask&-mask; i=bit.bit_length()-1; mask-=bit
   lo=indep(mask); hi=[0]+indep(mask&~graph[i])
   return [(lo[k] if k<len(lo) else 0)+(hi[k] if k<len(hi) else 0) for k in range(max(len(lo),len(hi)))]
 I=indep((1<<T)-1); D2=1-2*(I[2] if len(I)>2 else 0)/T**2
 fm=0
 for k in range(p+2):
   r=sum(a*math.comb(s,k) for s,a in enumerate(dist) if s>=k)
   s=I[k] if k<len(I) else 0
   assert r*T**k==total*s
   fm+=1
   if k>=2:
     Dk=1-s*math.factorial(k)/T**k
     assert D2<=Dk+1e-12 and Dk<=math.comb(k,2)*D2+1e-12 and math.comb(k,2)*D2-Dk<=k**4*n*M*D2+1e-12
 assert cc/T**2<=D2<=n*cc/T**2
 gap=math.exp(-1)-dist[0]/total
 assert gap+1e-12>=math.exp(-1)*(1-math.exp(-.5*D2))
 half=math.exp(-.5)-sum(a*2**-j for j,a in enumerate(dist))/total
 assert (2-math.exp(.5))*D2/8<=half+1e-12 and half<=math.exp(.5)*D2/8+1e-12
 dsp=[a/total for a in dist]+[0]*(42-len(dist))
 poi=[math.exp(-1)/math.factorial(k) for k in range(42)]
 tv=.5*sum(abs(a-b) for a,b in zip(dsp,poi))
 tv_err=abs(tv-3*D2/(4*math.e))/(n*M*D2)
 l1=sum(abs(dsp[k]-poi[k]*(1-D2*(k*k-3*k+1)/2)) for k in range(42))
 return total,fm,tv_err,l1/(n*M*D2)
sizes=fms=cnt=0;terr=perr=0
for p,max_n in [(3,4),(5,4),(7,3),(11,2)]:
 for y in range(2,p):
  for n in range(1,max_n+1):
   if pow(y,n,p)==1:continue
   a,b,c,d=check(p,y,n);cnt+=1;sizes+=a;fms+=b;terr=max(terr,c);perr=max(perr,d)
print(cnt,sizes,fms,terr,perr)
