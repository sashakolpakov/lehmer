P=(1,1,0,-1,-1,-1,-1,-1,0,1)
zero=(0,)*10
r=1.1762808182599175
powers=[r**i for i in range(10)]
def adv(v):
    l=v[-1]
    return tuple(s-l*p for s,p in zip((0,)+v[:-1],P))
def children(v):
    a=adv(v)
    for t in (-1,0,1): yield (a[0]+t,)+a[1:], t
def parents(v):
    for t in (-1,0,1):
      l=t-v[0]
      yield tuple(v[j]+l*P[j] for j in range(1,10))+(l,),t
back={zero:()}
for i in range(10):
    back={u:(t,)+path for v,path in back.items() for u,t in parents(v)}
print('back',len(back),flush=True)
w=adv((0,)*9+(1,))
start=[1]+[0]*10
front={w:()}
for depth in range(1,150):
    new={}
    for v,path in front.items():
      for u,t in children(v):
        if u in back:
          digits=list(reversed(start+list(path+(t,)+back[u])))
          print('degree', len(digits)-1,'plus',[i for i,d in enumerate(digits) if d==1], 'minus',[i for i,d in enumerate(digits) if d==-1],flush=True);exit()
        if abs(sum(a*b for a,b in zip(u,powers)))<1/(r-1)+1e-9:
            new[u]=path+(t,)
    if len(new)>2500:
        new={u:new[u] for u in sorted(new,key=lambda u:sum(s*s for s in u))[:2500]}
    front=new
