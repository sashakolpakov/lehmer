import sys, math, numpy as np
from scipy.ndimage import maximum_filter1d
from itertools import product
tau=1.176280818259917506544070338474035
q,d,S,T=map(int,sys.argv[1:5])
mask=list(map(int,sys.argv[5:])) or [i*q//d for i in range(d)]
A=np.array([tau**i for i in mask])
Q=tau**q
R=A.sum()/(Q-1)
K=math.ceil(S*R)+1
jj=np.arange(-K,K+1)
edges=[]
for v in product((-1,0,1),repeat=d):
    shift=np.dot(v,A)*S
    lo=np.maximum(-K,np.floor(Q*jj+shift-1e-7).astype(int))
    hi=np.minimum(K,np.ceil(Q*(jj+1)+shift+1e-7).astype(int)-1)
    good=lo<=hi
    m=math.ceil(Q)+3
    pt=np.floor(Q*jj+shift).astype(int)-1
    good2=(pt<=K)&(pt+m>=-K)
    idx=(pt+K+(m-1)//2).clip(0,2*K)
    edges.append((2**v.count(0)/4**d,good,lo,hi,good2,idx))
u=np.ones(2*K+1)
for i in range(T):
    # upper initial and terminal on all possible carry states in [-R,R]
    n=np.zeros_like(u)
    # A slightly enlarged padded max-filter. Entries go to zero beyond possible carry bins.
    m=math.ceil(Q)+6
    pad=np.r_[np.zeros(2*m),u,np.zeros(2*m)]
    filt=maximum_filter1d(pad,size=m,mode='constant',cval=0.)
    for weight,good,lo,hi,good2,idx in edges:
        id0=(lo+K+2*m+(m-1)//2+1).clip(0,len(pad)-1)
        n+=weight*good*filt[id0]
    u=n
    if i+1 in (10,25,50,100,T):
        gain=-math.log(u.max())/(i+1)
        print(mask,S,i+1,q*math.log(2)/gain, u.max()**(1/(i+1)))
