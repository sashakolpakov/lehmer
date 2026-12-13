import numpy as np
from collections import deque
import sys
def graph(f, radius, depth):
    deg=len(f)
    zero=(0,)*deg
    def step(v,c):
        return tuple((v[i-1] if i else c)-f[i]*v[-1] for i in range(deg))
    def back(v,c):
        a=(c-v[0])*f[0]
        return tuple(v[i]+f[i]*a for i in range(1,deg))+(a,)
    def ball(fn):
        S={zero}
        layer={zero}
        for at in range(depth):
            following={fn(v,c) for v in layer for c in (-1,0,1)}
            layer={x for x in following-S if max(map(abs,x))<=radius}
            S|=layer
            if not layer: break
        return S
    S=ball(step)&ball(back)
    def reachable(fn,S):
        V={zero}; layer={zero}
        while layer:
            layer={fn(x,c) for x in layer for c in (-1,0,1)}&S-V
            V|=layer
        return V
    S=reachable(step,S)&reachable(back,S)
    states=sorted(S); index={s:i for i,s in enumerate(states)}
    return np.array([[index.get(step(s,c),len(states)) for c in (-1,0,1)] for s in states]),states
def evaluate(edges,L,V):
    n=len(edges)
    costs=V.reshape(1,n)
    for _ in range(L):
        x=np.pad(costs,((0,0),(0,1)),constant_values=10000)
        a,b,c=(x[:,edges[:,i]] for i in range(3))
        same=np.minimum(np.minimum(a,c),b)+1
        costs=np.concatenate([np.minimum(a,same),np.minimum(c,same)])
    return costs.mean(axis=0)
if __name__=='__main__':
    case,radius,depth,L,loops=sys.argv[1:];radius,depth,L,loops=map(int,(radius,depth,L,loops))
    f=dict(plastic=[-1,-1,0],lehmer=[1,1,0,-1,-1,-1,-1,-1,0,1],gold=[-1,-1],pisot4=[-1,0,-1,-1],recip6=[1,0,0,-1,-1,-1],salem6=[1,0,-1,-1,-1,0])[case]
    edges,states=graph(f,radius,depth)
    print('states',len(states),flush=True)
    V=np.zeros(len(states))
    for iteration in range(loops+1):
        u=evaluate(edges,L,V); delta=(u-V)/L
        print(iteration,np.min(delta),np.max(delta),flush=True)
        V=u-u[states.index((0,)*len(f))]
