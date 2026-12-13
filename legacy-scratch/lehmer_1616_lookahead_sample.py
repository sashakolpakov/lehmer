from lehmer_1616_carry_search import graph, evaluate
import numpy as np
rng=np.random.default_rng(9323813)
f=[-1,-1,0]
g,ss=graph(f,10,30);z=ss.index((0,)*3);V=np.zeros(len(ss))
for i in range(6):
    U=evaluate(g,14,V); V=U-U[z]
for L in [20,24,28,32,48,64,128]:
    n=8000
    A=np.broadcast_to(V,(n,len(ss))).copy()
    for _ in range(L):
        signs=rng.integers(2, size=n).astype(bool)
        X=np.pad(A,((0,0),(0,1)),constant_values=10000)
        a,b,c=(X[:,g[:,i]] for i in range(3))
        A=np.minimum(np.minimum(np.minimum(a,b),c)+1,np.where(signs[:,None],a,c))
    print(L,(A.mean(axis=0)-V).min()/L,(A.mean(axis=0)-V).max()/L,flush=True)
