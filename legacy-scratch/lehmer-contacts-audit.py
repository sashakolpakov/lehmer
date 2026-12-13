from itertools import product
from collections import Counter
from math import comb
def audit(p,y,n):
 mod=pow(1-pow(y,n,p),-1,p)
 C=[1]; Fr=[0]; x={0:1}
 for k in range(1,n+1):
  xx=Counter()
  for a,b in x.items():
   for s,nu in ((-1,1),(0,2),(1,1)):xx[(y*a+s)%p]+=nu*b
  x=xx;C.append(x[0]);Fr.append(C[-1]-sum(Fr[j]*C[k-j] for j in range(1,k)))
 g=next((i for i in range(1,n+1) if C[i]>2**i),n)
 freq=[0]*(1<<n)
 for v in product((-1,0,1),repeat=n):
  a=0
  for s in v:a=(y*a+s)%p
  v0=a*mod%p; mask=0
  for j,s in enumerate(v):
   if v0==0:mask+=1<<j
   v0=(y*v0+s)%p
  freq[mask]+=2**v.count(0)
 sup=freq[:];by=Counter()
 for i in range(n):
  for mask in range(1<<n):
   if not((mask>>i)&1):sup[mask]+=sup[mask|1<<i]
 assert sum(freq)==4**n
 for mask in range(1,1<<n):
  vs=[j for j in range(n) if mask>>j&1];k=len(vs);gaps=[b-a for a,b in zip(vs,vs[1:]+[vs[0]+n])]
  a=b=1
  for gap in gaps:a*=C[gap];b*=Fr[gap]
  assert a==sup[mask] and b==freq[mask]
  if b and mask+1<1<<n: assert min(g for g in gaps if g>1)>=g
  by[k]+=b
 for k in range(1,n+1):
  tail=sum(by[j] for j in range(k,n+1))
  fy=2**k*C[n-k]
  assert fy<=tail
  U=1+2*sum(comb(n,2*j)*2**j for j in range(1,min(n//g,n//2)+1))
  assert tail<=U*fy
  assert by[k]==2**n if k==n else True
  if n-k<g-1:assert tail==2**n
  if 0<n-k<2*(g-1):assert by[k]==n*2**(k-1)*Fr[n-k+1]
 return (1<<n)-1,n
targets=patterns=thresholds=0
for p in [3,5,7,11,13,17,19,23]:
 for y in range(1,p):
  for n in range(1,9):
   if pow(y,n,p)==1:continue
   z,th=audit(p,y,n)
   patterns+=z;thresholds+=th;targets+=1
print(targets,patterns,thresholds)
