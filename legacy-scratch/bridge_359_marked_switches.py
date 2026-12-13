from collections import defaultdict,Counter
from itertools import combinations
n=31
p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]; v=(1,)+(0,)*9
columns=[]
for j in range(n):
 columns.append(v);v=tuple(a-p[i]*v[-1] for i,a in enumerate((0,)+v[:-1]))
assert max(sum(abs(c[i]) for c in columns) for i in range(10))<1<<15
sg={0,1,2,3,22,23,24,25,26,27,28}
keys=[(1 if i in sg else -1)*sum(v[j]*(1<<16)**j for j in range(10)) for i,v in enumerate(columns)]
def subs(keys):
 s=[0]
 for v in keys:s.extend([x+v for x in s])
 return s
left=defaultdict(list)
for i,k in enumerate(subs(keys[:15])):left[k].append(i)
zs=sorted([(j<<15)|i for j,k in enumerate(subs(keys[15:])) for i in left[-k] if i or j],key=int.bit_count)
prims=[]
for w in zs:
 if not any(x&w==x for x in prims):prims.append(w)
pp=defaultdict(list)
for a,b in combinations(prims,2):
 if a&b:continue
 w=a|b
 if w.bit_count()>18:continue
 pp[w].append((a,b))
def sites(w):return [j for j in range(n) if w>>j&1]
dist=Counter();pairs=[]
for w,ds in pp.items():
 for (a,b),(c,d) in combinations(ds,2):
  if (a^c).bit_count()>(a^d).bit_count():c,d=d,c
  k=(a^c).bit_count()
  dist[k]+=1;pairs.append((k,w.bit_count(),max(sites(w))-min(sites(w)),w,a,b,c,d))
print('diff counts',dist);print('top')
for k,ws,span,w,a,b,c,d in sorted(pairs)[:3]:
 print(k,ws,span,'first',sites(a),sites(b),'second',sites(c),sites(d))
 x=keys;blocks=[a,b,c,d]; no=0; ranked=0; by=Counter(); sel=sites(w)
 for m,ss in enumerate(subs([1<<j for j in sel])):
  val=[sum(x[i] for i in sites(z&ss)) for z in blocks]; 
  if sorted(val[:2])!=sorted(val[2:]):continue
  no+=1
  if val[0]!=0 and val[1]!=0 and val[0]!=val[1] and val[0]!=-val[1]:ranked+=1
  by[(m.bit_count(),val[:2]==val[2:])]+=1
 print('counters',no,ranked,1<<ws,flush=True)
