import itertools,math,random
import numpy as np, sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
x=sp.Symbol('x')
def inspect(p,qs=range(1,12)):
 d=len(p)-1
 A=np.zeros((d,d),dtype=object); A[1:,:-1]=np.eye(d-1,dtype=int); A[:,-1]=-np.array(p[:-1],dtype=int)
 v=np.eye(d,dtype=object)[:,0]; e=[]; o=[]
 for j in range(2*d):
  (e if j%2==0 else o).append(v.copy());v=A@v
 E=sp.Matrix(np.array(e).T); det=int(E.det(method='domain-ge')); O=sp.Matrix(np.array(o).T)
 if abs(det)<2:return
 l=[];last=abs(det)
 basis=E
 for i in range(d):
  basis=hermite_normal_form(basis.row_join(O[:,i])); now=abs(int(basis.det(method='domain-ge')));l.append(last//now);last=now
 assert last==1
 cols=np.vstack([np.pad(p,(i,d-1-i)) for i in range(d)]).T
 s=abs(np.diag(np.linalg.qr(cols)[1]))
 def b(r):return -math.log(math.comb(2*r,r))+r*math.log(4.)
 for q in qs:
  pi=[math.comb(2*q,q+i)**2/math.comb(4*q,2*q) for i in range(-q,q+1)]
  ix=d*b(2*q)-sum(math.log(sum(pi[q+j] for j in range(-q,q+1) if j%m==0)) for m in l)
  tau=math.sqrt((q+.5)/2); sig=math.sqrt(q/2)
  D=lambda t:sum(math.exp(-u*u/(2*t*t)) for u in range(-math.ceil(12*t),math.ceil(12*t)+1))
  qr=2*d*b(q)-sum(math.log(D(tau/sj)) for sj in s)
  gauss=2*d*math.log(D(sig))-sum(math.log(D(sig/sj)) for sj in s)
  if ix>max(qr,gauss,d*b(2*q))+.0001:
   P=sp.Poly(list(reversed(p)),x);print('candidate',p,q,l,ix,qr,gauss,d*b(2*q),'irr',P.is_irreducible,flush=True)
   if P.is_irreducible:return True
for p in ([1,1,0,-1,-1,-1,-1,-1,0,1,1],[-1,0,1,1],[1,1,-1,1,1],[-1,-1,0,1],[-1,-1,1,1,1],[1,0,-1,1,-1,0,1]):
 if inspect(p):break
else:
 for d in range(3,15):
  for p in itertools.product([-1,0,1],repeat=(d+1)//2):
   for c in (-1,1):
    x0=list((c,*p)+tuple(reversed(p))+(1,));x0=(x0[:len(x0)//2]+x0[len(x0)//2+len(x0)-d-1:]) if len(x0)>d+1 else x0
    if sum(v*v for v in x0)>9:continue
    if inspect(x0):quit()
