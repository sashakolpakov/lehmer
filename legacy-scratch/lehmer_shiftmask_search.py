from itertools import product
from math import log2
import numpy as np
from scipy.sparse import csr_matrix
def mats(k,lag=None):
    states=[(a,b) for a in range(1,k+1) for b in range(1,k+2)]
    idx={s:i for i,s in enumerate(states)}
    out=[]
    for e in (0,1):
        rows=[];cols=[]
        for i,(a,b) in enumerate(states):
            for s in ([0,1] if a>=k else [0]):
                for c in ([0,1] if b>=k else [0]):
                    if s-c+int(b in (1,k))+e not in (0,1):continue
                    target=1 if s else min(a+1,k), 1 if c else min(b+1,k+1)
                    rows.append(i);cols.append(idx[target])
        out.append(csr_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(states),len(states))))
    return out
k=12;M=mats(k)
def rate(w):
    f=np.ones(M[0].shape[0]); x=0.
    for t in range((220+len(w)-1)//len(w)):
        for b in w:f=M[b]@f
        top=f.max()
        f/=top
        x=log2(top)/len(w)
    return x
for sz in (1,2,3,4,5,6,7,8,9,10,12,16,24,30,40):
    ws={'0'*(sz-1)+'1'} if sz>9 else {''.join(w) for w in product('01',repeat=sz)}
    rs=sorted([(rate(list(map(int,w))),w) for w in ws if all(w<=w[i:]+w[:i] for i in range(1,len(w)))],reverse=True)
    if rs: print(sz,rs[:2],flush=True)
