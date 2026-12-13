import sys,itertools,collections
from math import gcd
import scipy.optimize as so
import scipy.sparse as sp
import numpy as np
def data(vals):
 F=collections.defaultdict(list)
 for i,y in enumerate(vals):F[y].append(i)
 rows=[]; indices={}
 for b,y in enumerate(vals):
  G=F[y]; masks=[]
  for s in sorted((b^w for w in G if w!=b),key=int.bit_count):
   if all(s&t!=t for t in masks):masks.append(s)
  K,V=0,0
  for s in masks:
   idx=indices.setdefault(s,len(indices))
   K|=1<<idx; V|=((b&s)<(s^(b&s)))<<idx
  rows.append((K,V))
 return F,rows,indices
def trial(vals,cap=18):
 F,R,I=data(vals)
 if len(I)>cap:return
 K=np.arange(2**len(I),dtype=np.uint32)
 for v,g in F.items():
  hits=np.zeros(len(K),bool)
  for b in g:
   mask,t=R[b];hits|=K&mask==t
  K=K[hits]
 words=[];cols=[]
 for b,(mask,v) in enumerate(R):
  idx,=np.nonzero(K&mask==v);words.extend([b]*len(idx));cols.extend(idx)
 m=sp.coo_matrix((np.ones(len(words)),(words,cols)),shape=(len(vals),len(K))).tocsr();rhs=[1/len(F[y]) for y in vals]
 res=so.linprog(np.zeros(len(K)),A_eq=m,b_eq=rhs,bounds=(0,None),method='highs')
 if res.success:return True,len(I),len(K)
 dual=so.linprog(c=rhs,A_ub=-m.T,b_ub=np.zeros(len(K)),bounds=[(-1,1)]*len(vals),method='highs')
 print('DUAL',len(I),len(K),dual.fun,'support',np.nonzero(np.abs(dual.x)>1e-6)[0].tolist(),flush=True)
 return False
def native(P,n):
 d=len(P)-1;a=(1,)+(0,)*(d-1);v=[(0,)*d]
 for _ in range(n):
  v+= [tuple(x+y for x,y in zip(a,b)) for b in v];a=tuple(x-P[j]*a[-1] for j,x in enumerate((0,)+a[:-1]))
 return v
if __name__=='__main__':
 for P in [[-1,-1,1],[-1,-1,0,1],[-1,-1,0,0,1],[1,-1,-1,-1,1],[1,1,0,-1,-1,-1,-1,-1,0,1,1]]:
  for n in range(3,15):
   v=native(P,n);r=trial(v,cap=19);print(P,n,r,flush=True)
   if r is False:quit()
   if r is None:break
 for n in range(4,10):
  count=0
  for p in [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131]:
   for x in range(2,p-1):
    if pow(x,2,p)==1:continue
    v=[0]
    for i in range(n):v += [(y+pow(x,i,p))%p for y in v]
    r=trial(v)
    if r is False:print('GEOM',n,p,x,flush=True);quit()
    count+=r is not None
  print(n,count,flush=True)
