from collections import defaultdict,Counter
from functools import lru_cache
import math
P=(1,1,0,-1,-1,-1,-1,-1,0,1,1);W=0x17e940d5
n=31;m=15
p=(1,)+(0,)*9;cols=[]
for i in range(n):
 cols.append(tuple(c if W>>i&1 else -c for c in p));p=tuple(c-P[j]*p[-1] for j,c in enumerate((0,)+p[:-1]))
assert all(sum(vec[j] for vec in cols)==0 for j in range(10))
def sums(a):
 v=[(0,)*10]
 for c in a:v.extend([tuple(x+y for x,y in zip(i,c)) for i in v]);
 return v
sl=defaultdict(list)
for mask,a in enumerate(sums(cols[:m])):sl[a].append(mask)
family={l | (r<<m) for r,b in enumerate(sums(cols[m:])) for l in sl.get(tuple(-v for v in b),[])}
# Atoms by direct test on all strictly smaller zero submasks already visited.
at=[]
for x in sorted(family-{0},key=int.bit_count):
 if not any(a&x==a for a in at):at.append(x)
by=defaultdict(list)
for a in at:
 b=a
 while b:
  j=b&-b;b-=j;by[j].append(a)
@lru_cache(None)
def solve(x):
 if x==0:return (1,)
 c=Counter()
 for a in by[x&-x]:
  if a&x!=a:continue
  for k,g in enumerate(solve(x^a)):c[k+1]+=g
 return tuple(c[j] for j in range(max(c)+1))
f=solve(2**n-1)
print('positive sites',[i for i in range(n) if W>>i&1]);print('all',len(family),'atoms',len(at),'per parts',f,'total',sum(f),'rate',math.log(sum(f))/n)
for kmax in [6,7,8,9,10,11,12,15,20]:
 @lru_cache(None)
 def cnt(x):
  if not x:return 1
  return sum(cnt(x^a) for a in by[x&-x] if a.bit_count()<=kmax and a&x==a)
 print(kmax,cnt(2**n-1))
