import functools,itertools,math,sympy as sp,sys,numpy as np
from collections import Counter
t=sp.symbols('t')
def prime(v):return v>1 and all(v%z for z in range(2,math.isqrt(v)+1))
def search(p,y,n):
 D=1<<n
 x=pow(1-pow(y,n,p),-1,p)
 pts=[]
 for j in range(D):
  w=tuple((j>>s)&1 for s in range(n));a=0
  for b in w:a=(a*y+b)%p
  a=a*x%p;tu=[]
  for b in w:tu.append(a);a=(a*y+b)%p
  pts.append(tu)
 adj=[sum(1<<j for j,P in enumerate(pts) if j!=i and any(a==b for a,b in zip(P,Q))) for i,Q in enumerate(pts)]
 def prod(a,b):
  c=[0]*(len(a)+len(b)-1)
  for i,v in enumerate(a):
   for j,w in enumerate(b):c[i+j]+=v*w
  return c
 ct=0
 @functools.lru_cache(None)
 def calc(mask):
  nonlocal ct
  if not mask:return (1,)
  ct+=1
  if ct>160000:raise OverflowError
  vertices=[j for j in range(D) if mask>>j&1]
  i=max(vertices,key=lambda i:(adj[i]&mask).bit_count())
  if not adj[i]&mask:
   return tuple(math.comb(len(vertices),a) for a in range(len(vertices)+1))
  S=1<<i;B=S
  while B:
   e=B&-B;B-=e
   f=adj[e.bit_length()-1]&mask&~S;S|=f; B|=f
  if S!=mask:return tuple(prod(calc(S),calc(mask^S)))
  m=mask^(1<<i)
  no=list(calc(m));yes=calc(m&~adj[i])
  if len(no)==len(yes):no.append(0)
  for k,v in enumerate(yes,1):no[k]+=v
  return tuple(no)
 try:C=calc((1<<D)-1)
 except OverflowError:return
 F=sp.Poly.from_list([(-1)**i*v for i,v in reversed(list(enumerate(C)))],t)
 for Z,k in F.sqf_list()[1]:
  if Z.degree()>2 and Z.degree()!=Z.count_roots(0,sp.oo):
   print('nonreal',p,y,n,'counts',C,'factor',Z.as_expr(),flush=True)
   return True
for n in (4,5,6):
 ticks=0
 for p in range(3,106):
  if not prime(p):continue
  for y in range(2,p):
   if pow(y,n,p)==1:continue
   z=search(p,y,n)
   if z:sys.exit()
   ticks+=1
 print('real/skip',n,ticks,flush=True)
