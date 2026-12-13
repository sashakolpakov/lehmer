from sympy import factorint, symbols
from itertools import product
from math import gcd
c=[1,1,0,-1,-1,-1,-1,-1,0,1]
def times(v):
 return [a-v[-1]*b for a,b in zip([0]+v[:-1],c)]
pows=[[1]+[0]*9]
for _ in range(140):pows.append(times(pows[-1]))
base=1<<42
def enc(v):return sum(a*base**i for i,a in enumerate(v))
v=[enc(x) for x in pows]
def set_of(vals,mod=None):
 S={0}
 for a in vals:S |= {b+a if mod is None else (b+a)%mod for b in S}
 return S
def f(t):return t**10+sum(a*t**j for j,a in enumerate(c))
mods=[]
for y in (11,17,23,43):
 p=max(factorint(f(y)))
 if p>10**8:mods.append((int(p),y))
print('mods',mods,flush=True)
ct=0; full=0; boundpairs=0; nontriv=0
for m in range(1,19):
 a=set_of([v[i]-v[i+m+1] for i in range(m)])
 b=set_of([v[i]-v[i+m] for i in range(m+1)])
 shared=len(a&b)
 # no alias from mixed radix, all difference component sizes smaller than base/2
 assert max(max(abs(x) for x in v) for v in pows[:2*m+1])*4*(m+1)<base//2
 boundpairs+=len(a)*len(b)
 vals=[]
 for p,y in mods:
  if pow(y,m,p)==1 or pow(y,m+1,p)==1:continue
  mm=set_of([(pow(y,i,p)-pow(y,i+m+1,p))%p for i in range(m)],p)
  nn=set_of([(pow(y,i,p)-pow(y,i+m,p))%p for i in range(m+1)],p)
  cm=len(mm&nn)
  assert len(mm)<=len(a) and len(nn)<=len(b)
  ct+=1
  if cm==shared and len(mm)==len(a) and len(nn)==len(b):full+=1
  vals.append(cm)
 if shared>2:nontriv+=1
 print('m',m,len(a),len(b),shared,vals,flush=True)
print('totals',ct,full,boundpairs,nontriv,flush=True)
