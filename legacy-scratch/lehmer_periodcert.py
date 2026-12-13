k=12
from math import log2
def matrix(mask_bit):
    out={}
    for a in range(1,k+1):
        for b in range(1,k+2):
            row=[]
            for s in ([0,1] if a>=k else [0]):
                for c in ([0,1] if b>=k else [0]):
                    if s-c+int(b in (1,k))+mask_bit in (0,1):
                        row.append((1 if s else min(k,a+1),1 if c else min(k+1,b+1)))
            out[a,b]=row
    return out
def apply(f,M):
    return {a:sum(f[b] for b in row) for a,row in M.items()}
Ms=[matrix(0),matrix(1)]
period='10001000100'
def cycle(f):
    for bit in period[::-1]:f=apply(f,Ms[int(bit)])
    return f
f=dict.fromkeys(Ms[0],1)
for _ in range(60): f=cycle(f)
g=cycle(f)
print('n',len(f),'positive',sum(bool(v) for v in f.values()),'empty',f[k,k+1], 'min',min(g[i]*10**12//f[i] for i in f if f[i]), 'max', max(-(-g[i]*10**12//f[i]) for i in f if f[i]))
for _ in range(19):g=cycle(g)
print(all(g[i]>=2**77*f[i] for i in f), sum(x!=0 for x in g.values()))
