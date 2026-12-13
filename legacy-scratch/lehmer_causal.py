import numpy as np
from math import log2
k=12
A,B=np.indices((k,k+1)); A+=1;B+=1
def learn(v,e,p): 
    choices=[]
    for s in (0,1):
        ca=[]
        for c in (0,1):
            mask=((A>=k) | (s==0)) & ((B>=k)|(c==0)) & np.isin(e+s-c+((B==k)|(B==1)),[0,1])
            v1=v[np.minimum(A,k-1) if not s else 0,np.minimum(B,k) if not c else 0]
            ca.append(np.where(mask,v1,0.))
        choices.append(ca[0]+ca[1])
    return choices[0]+choices[1] if not p else np.maximum(choices[0],choices[1])
def rate(w,p):
 v=np.ones((k,k+1));t=0
 for j in range(1000//len(w)+1):
    for e in map(int,w[::-1]):v=learn(v,e,p)
    z=v.max();v/=z
 return log2(z)/len(w)
for w in ['0','10001000100','0001001','01001001001000']:
 b,f=rate(w,0),rate(w,1)
 print(w,b,f,b-f,flush=True)
