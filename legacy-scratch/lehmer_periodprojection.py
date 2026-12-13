from collections import deque
from math import log2
k=12;B='10001000100'
def moves(bs,s,t):
    out=0
    for b in range(1,k+2):
        if not bs>>b&1: continue
        for c in ([0,1] if b>=k else [0]):
            if int(B[t])+s-c+int(b in (1,k)) in (0,1):
                out |= 1 <<(1 if c else min(b+1,k+1))
    return out
empty=(0,k,1<<(k+1)); states={empty:[]}; stack=deque([empty])
while stack:
    q=stack.popleft()
    t,a,bs=q
    for s in ([0,1] if a>=k else [0]):
        bn=moves(bs,s,t)
        if not bn: continue
        n=((t+1)%len(B),1 if s else min(k,a+1),bn)
        states[q].append(n)
        if n not in states:states[n]=[];stack.append(n)
f=dict.fromkeys(states,1)
for i in range(1001):
    g={q:sum(f[n] for n in ns) for q,ns in states.items()}
    if i==989:save=g.copy()
    f=g
print(len(f),log2(f[empty]/save[empty])/11)
