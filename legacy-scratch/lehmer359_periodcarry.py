from itertools import product
import numpy as np
import sys
x=1.1762808182599175
n=int(sys.argv[1]) if len(sys.argv)>1 else 13
W=[int(v) for v in sys.argv[2:]] or [0,5,9]
P=np.array([1,1,0,-1,-1,-1,-1,-1,0,1],dtype=np.int32)
I=np.eye(10,dtype=np.int32)
T=np.roll(I,1,axis=1);T[-1]=-P
Ti=np.rint(np.linalg.inv(T)).astype(np.int32);assert np.array_equal(T@Ti,I)
Q=np.linalg.matrix_power(T,n)
Qi=np.linalg.matrix_power(Ti,n)
powers=np.array([np.linalg.matrix_power(T,w)[0] for w in W])
digits=np.array(list(product([-1,0,1],repeat=len(W))),dtype=np.int32)
M=len(digits)
V=digits@powers
zero=np.zeros((1,10),dtype=np.int32)
evalhi=x**np.arange(10); evallo=x**(-np.arange(10))
Uhi=max(V@evalhi)/(x**n-1)
Ulo=max(V@evallo)/(1-x**(-n))
def step(S,D,U,ev,depth):
 a,w=S; T=Q if D else Qi; dvec=V if D else V@Qi;av=a@T; va=av@ev
 cc=[];ww=[]
 for i,z in enumerate(dvec):
  if depth==1 and np.all(z==0):continue
  mask=abs(va+z@ev)<U+1e-6
  if not mask.any():continue
  cc.append(av[mask]+z);ww.append(w[mask]*np.uint64(M)+np.uint64(i))
 if not cc:return (np.empty((0,10),dtype=np.int32),np.empty(0,dtype=np.uint64))
 a=np.concatenate(cc);w=np.concatenate(ww)
 a,indices=np.unique(a,axis=0,return_index=True)
 return a,w[indices]
def decode(w,t):
 s=[]
 for i in range(t):w,c=divmod(int(w),M);s.append(c)
 return list(reversed(s))
def match(H,G,A,B):
 if not len(H[0]) or not len(G[0]):return
 v=np.void(40);hi=np.ascontiguousarray(H[0]).view(v).ravel();lo=np.ascontiguousarray(-G[0]).view(v).ravel()
 u,ii,jj=np.intersect1d(hi,lo,return_indices=True)
 if len(ii):
  a=decode(H[1][ii[0]],A);b=decode(G[1][jj[0]],B)
  lower=b+list(reversed(a))
  terms=[(n*j+i,int(w)) for j,d in enumerate(lower) for i,w in zip(W,digits[d]) if w]
  vector=sum(w*np.linalg.matrix_power(T,0)[0].astype(object)@np.linalg.matrix_power(T.astype(object),i) for i,w in terms)
  assert not any(vector),(vector,terms)
  print('FOUND',A+B,terms,flush=True);sys.exit(0)
h=l=(zero,np.array([0],dtype=np.uint64))
for i in range(1,14):
 H=step(h,True,Uhi,evalhi,i);L=step(l,False,Ulo,evallo,i)
 print(i,len(H[0]),len(L[0]),flush=True)
 match(H,l,i,i-1);match(H,L,i,i)
 h,l=H,L

