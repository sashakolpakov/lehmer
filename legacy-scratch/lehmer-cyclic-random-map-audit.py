from itertools import combinations
from collections import Counter
from math import comb,exp
import numpy as np

def cyc_trace_family(p,y,n):
    allcyc={}
    mu={}
    simple_weight=0
    exp_max=0
    selfchecks=0
    for j in range((n+1)//2,2*n+1):
        at=[0]*p; pv=pow(1-pow(y,j,p),-1,p)
        for tape in range(1<<j):
            off=0
            for t in range(j): off=(y*off+(tape>>t&1))%p
            x=off*pv%p;tour=[]
            for t in range(j):
                tour.append(x);x=(y*x+(tape>>t&1))%p
            assert x==tour[0];at[tour[0]]+=1; selfchecks+=1
            if len(set(tour))!=j:continue
            m=tour.index(min(tour)); key=tuple(tour[m:]+tour[:m]);allcyc[key]=sum(1<<i for i in key)
        mu[j]=np.array(at)/(1<<j)
    return allcyc,mu,selfchecks

def run(p,y):
    n=p.bit_length()-1; cycles,mu,selfch=cyc_trace_family(p,y,n); locations={}
    sz=1<<p
    succ=[(y*x)%p for x in range(p)]
    marks0=np.zeros(sz,dtype=np.int64); moments=np.zeros(sz,dtype=np.float64)
    for m in range(sz):
        seen=0; found=[]
        for v in range(p):
            if seen>>v&1:continue
            path=[];x=v
            while not seen>>x&1:
                path.append(x);seen|=1<<x
                x=(succ[x]+(m>>x&1))%p
            if x not in path:continue
            cyc=path[path.index(x):];j=len(cyc)
            if (n+1)//2<=j<=2*n:
                a=cyc.index(min(cyc));c=tuple(cyc[a:]+cyc[:a]);assert c in cycles;found.append(cycles[c]); locations[c]=locations.get(c,0)+1
        for r in range(1,len(found)+1):
            for cc in combinations(found,r):
                u=sum(cc);marks0[u]+=(-1)**(r+1)
    for c in cycles: assert locations[c]==(1<<(p-len(c)))
    for i in range(p):
        a=marks0.reshape((-1,(1<<i)*2));a[:,(1<<i):]+=a[:,:(1<<i)]
    for c,mask in cycles.items(): moments[mask]+=2**-len(c)
    for i in range(p):
        a=moments.reshape((-1,(1<<i)*2)); a[:,(1<<i):]+=a[:,:(1<<i)]
    b1=np.zeros(sz); pairchecks=0
    for c,mask in cycles.items():
        for d,dmask in cycles.items():
            if mask&dmask:
                b1[mask|dmask]+=2**(-len(c)-len(d));pairchecks+=1
    for i in range(p):
        a=b1.reshape((-1,(1<<i)*2)); a[:,(1<<i):]+=a[:,:(1<<i)]
    assert np.all(abs(marks0/sz-(1-np.exp(-moments)))<=b1+1e-12)
    assert b1[-1]<=sum(mu.values())@sum(mu.values())+1e-12
    return sz,len(cycles),selfch,pairchecks,max(abs(marks0/sz-(1-np.exp(-moments))))
tot=Counter();maxe=0
for p in (5,7,11,13,17):
 n=p.bit_length()-1
 yy=range(2,p) if p<17 else [3]
 for y in yy:
    if any(pow(y,i,p)==1 for i in range(1,2*n+1)):continue
    z,k,s,pc,e=run(p,y)
    tot.update(dict(configs=1,maps=z,subsets=z,cycles=k,tapes=s,overlap=pc)); maxe=max(e,maxe)
print(tot,maxe)
