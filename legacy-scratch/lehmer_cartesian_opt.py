from scipy.optimize import brentq
import numpy as np
from math import log2
from random import Random
from itertools import product
k=12
# 2x2 symbol (background bit, mask J)
M={}
for b,j in product(range(2),repeat=2):
 mat=np.zeros((k+1,k+1))
 for state in range(1,k+2):
    for c in ([0,1] if state>=k else [0]):
        out=b-c+int(state in (1,k))
        if out in ((0,) if j else (0,1)):
            mat[state-1,(1 if c else min(k+1,state+1))-1]+=1
 M[2*b+j]=mat
A={}
for j in range(2):
 mat=np.zeros((k,k))
 for state in range(1,k+1):
    for v in ([0,1] if state==k and j else [0]):
        mat[state-1,(1 if v else min(k,state+1))-1]+=1
 A[j]=mat
def prod(w):
 m=M[w[0]]
 for l in w[1:]:m=m@M[l]
 return m
def scores(w):
 m=prod(w)
 h=np.max(abs(np.linalg.eigvals(m)))
 if not h: return 0,0
 h=log2(h)/len(w)
 a=A[w[0]%2]
 for l in w[1:]:a=a@A[l%2]
 return log2(np.max(abs(np.linalg.eigvals(a))))/len(w),h
rng=Random(1337)
target=.230142438612
for l in range(7,29):
 best=None
 for restart in range(7):
    w=rng.choices([0,1,2,3],weights=[.68,.05,.25,.02],k=l)
    a,c=scores(w)
    fit=lambda a,c: c+min(0,a+c-target-.004)*2
    s=fit(a,c)
    for t in range(170):
        ww=w.copy()
        for idx in rng.sample(range(l),k=rng.choice([1,1,1,2,2,3])): ww[idx]=rng.choice([0,1,2,3])
        aa,cc=scores(ww); ss=fit(aa,cc)
        if ss>=s or rng.random()<.012:w,a,c,s=ww,aa,cc,ss
        z=(ss,aa,cc,''.join(map(str,ww)))
        if best is None or z>best:best=z
 print(l,*best,flush=True)
