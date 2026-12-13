from semigroup_global_sections import *
from fractions import Fraction as Q
P=[1,1,0,-1,-1,-1,-1,-1,0,1,1];n0=int(sys.argv[1]);n1=int(sys.argv[2]);v=native(P,n0);beta=1.176280818259917
F=collections.defaultdict(list)
for b,y in enumerate(v):F[y].append(b)
d=len(P)-1;a=(1,)+(0,)*(d-1);hu=[((0,)*d,0.0)]
for j in range(n1):
 if j>=n0:hu+= [(tuple(x+y for x,y in zip(w,a)),f+beta**j) for w,f in hu]
 a=tuple(x-P[k]*a[-1] for k,x in enumerate((0,)+a[:-1]))
H=sorted(enumerate(hu),key=lambda w:w[1][1])
eq={};rhs={};origin={}
def handle(b,sig,length):
 sitems=list(sig.items());from itertools import combinations
 k={t:s for h in [2,4] for terms in combinations(sitems,h) for t,s in [(tuple(sorted(mask for mask,_ in terms)),__import__('math').prod(s for mask,s in terms))]}
 t=Q(2**len(sig),length)-1;e={b:Q(1)}
 while k:
  j=min(k)
  if j not in eq:
   c=k[j];eq[j]={u:Q(z,c) for u,z in k.items()};rhs[j]=t/c;origin[j]={i:y/c for i,y in e.items()};break
  c=k[j];t-=c*rhs[j]
  for u,z in eq[j].items():
   k[u]=k.get(u,0)-c*z
   if not k[u]:del k[u]
  for i,y in origin[j].items():
   e[i]=e.get(i,0)-c*y
   if not e[i]:del e[i]
 else:
  if t:return t,e
for y,bits in sorted(F.items(),key=lambda v:v[1][0]):
 if len(bits)<3:continue
 target=sum(z*beta**j for j,z in enumerate(y))
 if target>=beta**n1-0.01:continue
 g=bits.copy()
 for k,(w,t) in H[1:]:
  if t>target+.01:break
  g.extend((k<<n0)+i for i in F.get(tuple(x-z for x,z in zip(y,w)),[]))
 for b in g:
  moves=[];signs={}
  for m in sorted((b^c for c in g if b!=c),key=int.bit_count):
   if all(f&m!=f for f in moves):moves.append(m);signs[m]=(1 if (b&m)<(m^(b&m)) else -1)
  if len(moves)>5:continue
  e=handle(b,signs,len(g))
  if e:
   print('WIT',n0,n1,b,e,flush=True);quit()
print('none',n0,n1,flush=True)
