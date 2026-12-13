import itertools
from collections import Counter,defaultdict
from math import comb
import sympy as sp
x=sp.symbols('x')
def sweep(p,y,M):
 fs=[tuple((y*i+(mask>>i&1))%p for i in range(p)) for mask in range(1<<p)]
 dist=Counter({tuple(range(p)):1});cache={}
 ret=[]
 for n in range(1,M+1):
  nextd=Counter()
  for h,ct in dist.items():
   if not h in cache:
    cache[h]=Counter(tuple(f[i] for i in h) for f in fs)
   for nxt,w in cache[h].items():nextd[nxt]+=ct*w
  dist=nextd
  if pow(y,n,p)==1:continue
  law=Counter()
  for h,c in dist.items():law[sum(i==k for i,k in enumerate(h))]+=c
  F=sp.Poly.from_list([(-1)**j*sum(v*comb(t,j) for t,v in law.items() if t>=j) for j in range(p,-1,-1)],x).primitive()[1]
  nr=F.degree()-sum(k for _,k in F.intervals())
  if nr:
   print('nonreal',p,y,n,nr,F.as_expr(),flush=True);return True
  ret.append(n)
 print('all real',p,y,len(ret),flush=True)
if __name__=='__main__':
 for p in (3,5):
  for y in range(2,p):
   sweep(p,y,22)
