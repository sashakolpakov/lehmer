import numpy as np,sys,math
P=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
roots=np.roots(P[::-1]); q=min(a.real for a in roots if abs(a.imag)<1e-12)
V=np.array([a**np.arange(10) for a in roots]).T
C=(1/(1-q))+1e-7
def step(v,d):
    t=(d-v[0])
    return tuple(v[i]+t*P[i] for i in range(1,10))+(t,)
def reverse(v,d):
    return (d-v[-1],)+tuple(v[i-1]-v[-1]*P[i] for i in range(1,10))
zero=(0,)*10; target=(1,)+(0,)*9
for _ in range(11): target=step(target,0)
def explore(front,w,fn,opposite,cap,maxsteps):
    for i in range(maxsteps):
        new={}
        for v,word in front.items():
            for d in (0,-1,1):
                nv=fn(v,d)
                if nv in opposite:
                    return nv,word+(d,),opposite[nv],front
                if nv not in new:
                    new[nv]=word+(d,)
        keys=list(new)
        vals=np.abs(np.asarray(keys) @ V)
        vmax=vals[:,np.argmax(abs(roots))] if fn is reverse else vals[:,np.argmin(abs(roots))]
        score=np.sum(vals**2,axis=1)+1.e4*np.maximum(vmax-cap,0)
        inds=np.argsort(score)[:w]
        front={keys[j]:new[keys[j]] for j in inds if vmax[j]<=cap+1e-6}
        if not front: break
    return None,None,None,front
w=int(sys.argv[1])
_,_,_,back=explore({zero:()},w,reverse,{},4.5,16)
print('back',len(back),flush=True)
v,fwd,b,_=explore({target:()},w,step,back,C,90)
if v is not None:
    ds=fwd+b[::-1]
    while ds[-1]==0:ds=ds[:-1]
    r=target
    for d in ds:r=step(r,d)
    assert r==zero
    print('solution',len(ds),ds,flush=True)
