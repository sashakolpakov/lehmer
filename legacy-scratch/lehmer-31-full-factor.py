from collections import defaultdict,Counter
from functools import lru_cache
import math
n=31
m=n//2
p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
v=(1,)+(0,)*9
columns=[]
for j in range(n):
 columns.append(v);v=tuple(a-p[i]*v[-1] for i,a in enumerate((0,)+v[:-1]))
print('max sum coefficient',max(sum(abs(v[i]) for v in columns) for i in range(10)),flush=True)
base=1<<16
keys=[sum(v[j]*base**j for j in range(10)) for v in columns]
def subsets(keys):
 s=[0];
 for v in keys:s.extend([x+v for x in s]);
 return s
left=defaultdict(list)
for i,v in enumerate(subsets(keys[:m])):left[v].append(i)
total=sum(keys);print('even?',total%2,flush=True);total//=2
words=[(j<<m)+i for j,u in enumerate(subsets(keys[m:])) for i in left[total-u]]
print('words',len(words),flush=True)
Zs=Counter();best=0;bdata=None
for i,w in enumerate(words):
 if w.bit_count()>15: continue
 subs=sorted((w^u for u in words if w!=u),key=int.bit_count)
 a=[];amasks=defaultdict(list)
 for s in subs:
  if any(t&s==t for t in a):continue
  a.append(s);b=s
  while b:
   bit=b&-b;b-=bit;amasks[bit].append(s)
 @lru_cache(None)
 def count(s):
  if not s:return 1
  return sum(count(s^t) for t in amasks[s&-s] if t&s==t)
 z=count((1<<n)-1);Zs[z]+=1
 if z>best:
  best=z;bdata=(w,a);print('best',best,hex(w),len(a),flush=True)
print('hist',Zs,'best',best,bdata[0], [.0] if best==0 else math.log(best)/n,flush=True)
