from itertools import product
p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]; v=(1,)+(0,)*9; cols=[]
for j in range(24):
 cols.append(v);v=tuple(a-p[i]*v[-1] for i,a in enumerate((0,)+v[:-1]))
positive={1,3,22,23}; A={3,6,9,21,22};B={1,7,8,12,16,17,23};C={3,8,9,16,17,22};D={1,6,7,12,21,23};sites=sorted(A|B)
vals={i:(1 if i in positive else -1)*sum(x*(1<<16)**j for j,x in enumerate(cols[i])) for i in sites}
assert max(sum(abs(cols[i][j]) for i in sites) for j in range(10))<1<<15
for w in [A,B,C,D]:
 l=list(w);zero=sum(sum(v*vals[i] for v,i in zip(bits,l))==0 for bits in product(range(2),repeat=len(l))); print('part',l,'zero subsums',zero)
from collections import Counter
stats=Counter()
for bits in product(range(2),repeat=len(sites)):
 red={i for i,bit in zip(sites,bits) if bit};u,v,w,z=[sum(vals[i] for i in red&x) for x in [A,B,C,D]]
 if u==w:stats['fixed']+=1
 if u==w and u*v!=0 and u!=v and u!=-v:stats['fixed_good']+=1
 if u==w and all(i*u+j*v!=0 for i in range(-2,3) for j in range(-2,3) if i or j):stats['fixed_dissoc2']+=1
 if sorted((u,v))==sorted((w,z)):stats['unlinked']+=1
 if sorted((u,v))==sorted((w,z)) and all(i*u+j*v!=0 for i in range(-2,3) for j in range(-2,3) if i or j):stats['unlinked2']+=1
print(stats)
stats=Counter()
from fractions import Fraction
for bits in product(range(2),repeat=len(sites)):
 red={i for i,bit in zip(sites,bits) if bit}; vectors=[[sum((1 if i in positive else -1)*cols[i][k] for i in red&x) for k in range(10)] for x in [A,B,C,D]]
 u,v,w,z=vectors; fixed=u==w; unlinked=fixed or v==w
 if not unlinked: continue
 independent=any(u[i]*v[j]!=u[j]*v[i] for i in range(10) for j in range(i))
 if independent: stats['unlinked_rank2']+=1; stats['fixed_rank2']+=fixed
print(stats)
