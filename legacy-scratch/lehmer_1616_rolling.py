import numpy as np
from lehmer_1616_carry_search import graph
import sys
f=[-1,-1,0]
rad,depth,L,T=map(int,sys.argv[1:])
g,ss=graph(f,rad,depth); n=len(ss); z=ss.index((0,)*3); scale=100000
v=np.zeros((2**L,n),dtype=np.int32)
for it in range(T):
    avg=(v[::2]+v[1::2]+1)//2
    x=np.pad(avg,((0,0),(0,1)),constant_values=10000*scale)
    a,b,c=(x[:,g[:,i]] for i in range(3))
    other=scale+np.minimum(np.minimum(a,c),b)
    u=np.concatenate([np.minimum(a,other),np.minimum(c,other)])
    delta=u-v
    v=u-u[0,z]
    if it%10==9 or it==T-1:
        print(L,n,it,(delta.min()/scale,delta.max()/scale),flush=True)
