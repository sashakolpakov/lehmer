import numpy as np
from fractions import Fraction
from math import pi, floor, exp, log
from itertools import product
from cmath import phase
from numpy.linalg import eig
# Use the residual dynamics directly in Z[beta] to construct the automaton.
beta=1.324717957244746; degree=3
start=(1,0,0); zero=(0,0,0); states=[start]; edges=[]
for state in states:
 a,b,c=state
 for bit in (0,1):
  nxt=(c,a-bit+c,b); x=sum(v*beta**j for j,v in enumerate(nxt))
  if x < -1e-9 or x >= 1+beta+beta**2-1e-9: continue
  if nxt not in states: states.append(nxt)
  edges.append((states.index(state),bit,states.index(nxt)))
N=len(states); assert N==13
M=np.zeros((2,N,N),dtype=int); start=0; done=states.index(zero)
for l,b,r in edges: M[b,l,r]=1
rho=max(abs(eig(M.sum(axis=0))[0]))
small=0; residuals=0; fibres=0; maxerr=0
for n in range(5,21):
 patterns=[(start,0)]
 for i in range(n): patterns=[(r,word+(b<<i)) for l,word in patterns for left,b,r in edges if left==l]
 words=[w for l,w in patterns if l==done]; F=np.array([[(w>>i)&1 for i in range(n)] for w in words]); D=F.copy(); D[:,0]-=1
 for i in range(2,n):
  D[:,i]+=D[:,i-2]
  if i>=3: D[:,i]+=D[:,i-3]
 assert not np.any(D[:,-3:]);D=D[:,:-3]; residuals+=len(words)
 for p in (7,17,23,47):
  for y in range(1,p):
   Y=np.array([pow(y,j,p) for j in range(n)]); X=(F@Y)%p; q=(1-y*y-y**3)%p
   assert np.all((1+q*(D@Y[:n-3])-X)%p==0)
   for t in range(1,p,3):
    a=((t*q*Y[:n-3]+p//2)%p-p//2)/p
    phi=np.exp(2j*pi*(D@a)).mean()
    expected=np.exp(2j*pi*((X*t)%p)/p).mean()*np.exp(-2j*pi*t/p)
    a0=a[0];a[0]=0;bulk=np.exp(2j*pi*(D@a)).mean(); correct=np.exp(-2j*pi*a0)
    maxerr=max(maxerr,abs(phi-expected),abs(phi-correct*bulk-(1-correct)/len(words)))
    small+=1
 assert len(words)==int(np.linalg.matrix_power(M.sum(axis=0),n)[start,done])
print('small Fourier comparisons',small,'distinct (width,word) records',residuals,'largest error',maxerr);assert maxerr<1e-11
# Flat quotient phase h. D(1)=1-F(1). This uses the simple root of a tilted transfer matrix.
def cumul(n):
 v=np.zeros((3,N));v[0,start]=1
 for _ in range(n):
  a,b,c=v; v=np.array([a@(M[0]+M[1]), b@(M[0]+M[1])+a@M[1], c@(M[0]+M[1])+(2*b+a)@M[1]])/rho
 a,b,c=v[:,done];return c/a-(b/a)**2
for n in (128,512,2048,8192):
 h=.07*n**(-.25); mat=(M[0]+np.exp(2j*pi*h)*M[1])/rho; v0=np.linalg.matrix_power(M.sum(axis=0)/rho,n)[start,done]; val=np.linalg.matrix_power(mat,n)[start,done]/v0
 leading=2*pi**2*h*h*cumul(n);actual=-log(abs(val));print('flat direction',n,'energy',round(n*h*h,6),'negative log',round(actual,8),'quadratic',round(leading,8),'ratio',round(actual/leading,8)); assert abs(actual/leading-1)<.005
