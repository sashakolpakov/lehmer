from math import log2
k=12; start=(k,k+1);states=[start]; transitions={}; seen={start}
for a,b in states:
    opts=[]
    for s in (0,1):
        for c in (0,1):
            if s and a<k or c and b<k:continue
            if not 0<=s-c+int(b in (1,k))<=1:continue
            nxt=(1 if s else min(a+1,k), 1 if c else min(b+1,k+1))
            opts.append(nxt)
            if nxt not in seen:
                seen.add(nxt);states.append(nxt)
    transitions[a,b]=opts
f=dict.fromkeys(states,1); cache=None
for n in range(2201):
    if n==20:cache=f.copy()
    if n in (100,200,500,1020,2020):
        print(n, min((log2(f[a])-log2(cache[a]))/(n-20) for a in states), max((log2(f[a])-log2(cache[a]))/(n-20) for a in states))
        if n==1020: print("exact",all(f[a]>= cache[a]*(2**308) for a in states))
    f={a:sum(f[b] for b in opts) for a,opts in transitions.items()}
