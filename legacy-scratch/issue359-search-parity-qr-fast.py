import math,itertools,random
import numpy as np,sympy as sp
x=sp.Symbol('x')
def logb(q):return -math.log(math.comb(2*q,q))+q*math.log(4)
qs=(1,2,3,4,6,10,20)
B=np.array([logb(q) for q in qs]); B2=np.array([logb(2*q) for q in qs]);tau=np.sqrt((np.array(qs)+.5)/2); sig=np.sqrt(np.array(qs)/2)
ks=np.arange(1,35)
def logD(x):
 return np.log(1+2*np.exp(-ks**2/(2*np.asarray(x)[...,None]**2)).sum(axis=-1))
logDs=logD(sig)
def test(p):
 d=len(p)-1
 G=np.correlate(p,p,'full')[d:]
 gram=G[abs(np.arange(d)[:,None]-np.arange(d)[None,:])]
 sj=np.linalg.cholesky(gram).diagonal()
 QR=2*d*B-logD(tau[:,None]/sj[None,:]).sum(axis=1)
 RG=2*d*logDs-logD(sig[:,None]/sj[None,:]).sum(axis=1)
 if min(np.maximum(QR,RG)-d*B2)>math.log(100):return
 a=sp.Poly.from_list(p[::2][::-1],x);b=sp.Poly.from_list(p[1::2][::-1],x)
 J=abs(int(a.resultant(b)))
 if J<2: return
 A=np.zeros((d,d),dtype=object); A[1:,:-1]=np.eye(d-1,dtype=int); A[:,-1]=-np.array(p[:-1],dtype=int)
 v=np.eye(d,dtype=object)[:,0];e=[];o=[]
 for j in range(2*d):
  (e if j%2==0 else o).append(v.copy());v=A@v
 E=sp.Matrix(np.array(e).T); O=sp.Matrix(np.array(o).T)
 from sympy.matrices.normalforms import hermite_normal_form
 last=J; mod=[];basis=E
 for i in range(d):
  basis=hermite_normal_form(basis.row_join(O[:,i]));now=abs(int(basis.det(method='domain-ge')));mod.append(last//now);last=now
 for i,q in enumerate(qs):
  I=d*B2[i]-sum(math.log(sum(math.comb(2*q,q+j)**2/math.comb(4*q,2*q) for j in range(-q,q+1) if j%m==0)) for m in mod)
  if I>max(QR[i],RG[i],d*B2[i])+.0001:
   P=sp.Poly.from_list(p[::-1],x)
   if P.is_irreducible:
    print(p,q,mod,I,QR[i],RG[i],d*B2[i],flush=True);return True
for d in range(3,14):
 print('degree',d,flush=True)
 for p in itertools.product([-1,0,1],repeat=d-1):
  for c in [-1,1]:
   if test([c]+list(p)+[1]):quit()
