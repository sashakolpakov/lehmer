import math
from collections import Counter
from fractions import Fraction
import numpy as np
pair=[(0,0),(1,0),(-1,0),(0,1),(0,-1)]
A=Counter({(0,0):25})
for i,j in pair:
 for u,v in pair: A[i+u,j+v]-=1
def compute(L):
 n=4*L+1;c=2*L
 mat=np.zeros((n,n),dtype=object); mat[c,c]=1
 numer=np.zeros_like(mat);lcd=math.lcm(*range(1,L+1))
 for h in range(1,L+1):
  B=np.zeros_like(mat);lo=c-2*(h-1);hi=c+2*(h-1)+1
  for (i,j),v in A.items():
   B[lo+i:hi+i,lo+j:hi+j]+=v*mat[lo:hi,lo:hi]
  mat=B
  numer+=(25**(L-h)*(lcd//h))*mat
 den=25**L*lcd
 best=(numer[c,c], None)
 for k in range(2,2*L+1):
  for j in range(1,min(k,2*L+1-k)):
   if math.gcd(j,k)!=1:continue
   for a in (1,-1):
    rr=numer[c,c]
    for b in range(1,2*L//(k+j)+1):rr+=2*a**b*numer[c+b*k,c-b*j]
    if rr<best[0]:best=(rr,(j,k,a))
 print('L',L,'min',float(best[0]/den),'arg',best[1],'upper',5*math.exp(-.5*float(best[0]/den)),'exact',Fraction(best[0],den),flush=True)
for L in (8,12,16,18,20,24,32): compute(L)
