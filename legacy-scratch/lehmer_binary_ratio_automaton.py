from math import log
from collections import defaultdict,deque
from itertools import product
import numpy as np
from sympy import Poly,symbols
T=symbols('t')

def det_dfa(p,b,max_states=7500):
 d=len(p);zero=(0,)*d; vec=b**np.arange(d)
 bound=1/(b-1)+1e-5
 graph={}; rev=defaultdict(list); stack=[zero]
 while stack:
  c=stack.pop()
  if c in graph:continue
  if len(graph)>max_states: return None
  nx=[v-c[-1]*w for v,w in zip((0,*c[:-1]),p)]
  graph[c]={}; 
  for delta in [-1,0,1]:
   nxt=(nx[0]+delta,*nx[1:])
   if abs(np.dot(nxt,vec))>bound: continue
   graph[c][delta]=nxt;rev[nxt].append(c)
   if nxt not in graph: stack.append(nxt)
 good={zero};stack=[zero]
 while stack:
  c=stack.pop()
  for v in rev[c]:
   if v not in good:good.add(v);stack.append(v)
 # states are carries from all strictly smaller words than read so far
 start=frozenset();nodes=[]; graph2={};stack=[start]
 while stack:
  s=stack.pop()
  if s in graph2:continue
  if len(graph2)>max_states:return None
  graph2[s]=[];nodes.append(s)
  for digit in [0,1]:
   nxt=set()
   if digit and graph[zero].get(1) in good:nxt.add(graph[zero][1])
   for c in s:
    for delta in [digit-1,digit]:
     if graph[c].get(delta) in good: nxt.add(graph[c][delta])
   if zero in nxt: continue
   v=frozenset(nxt);graph2[s].append(v)
   if v not in graph2:stack.append(v)
 nodeid={v:i for i,v in enumerate(nodes)}
 return [[nodeid[w] for w in graph2[v]] for v in nodes]

def check(p,b,maxn=600):
 tr=det_dfa(p,b)
 if tr is None: return
 counter=[0]*len(tr);counter[0]=1; ys=[1]
 for n in range(1,maxn+1):
  new=[0]*len(tr)
  for i,row in enumerate(tr):
   for k in row: new[k]+=counter[i]
  counter=new;ys.append(sum(new))
  if n%2==0:
   excess=log(ys[n])-log(ys[n//2])-(n//2)*log(b)
   if excess < -1e-8:
    print('fail',p,b,len(tr),n//2,ys[n//2],ys[n],excess,flush=True);return True

if __name__=='__main__':
 checked=0
 for d in range(2,11):
  for tail in product((-1,0,1),repeat=d):
   if not tail[0] or sum(tail)>=-1:continue
   roots=np.roots((1,*tail[::-1]));ext=[v for v in roots if abs(v)>1.0000001]
   if len(ext)!=1 or abs(ext[0].imag)>1e-10 or not 1<ext[0].real<2:continue
   if any(abs(abs(v)-1)<1e-6 for v in roots):continue
   if not Poly.from_list([1,*tail[::-1]],gens=T).is_irreducible:continue
   if check(tail,ext[0].real):raise SystemExit()
   checked+=1
  print('finished',d,checked,flush=True)
