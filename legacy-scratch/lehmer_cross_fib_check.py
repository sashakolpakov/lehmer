from collections import Counter,defaultdict
from itertools import groupby
from fractions import Fraction
from math import prod, sqrt
def runs(items):
    return [(k,len(list(v))) for k,v in groupby(items)]
def bits(b,w):return tuple(b>>i&1 for i in range(w))
F=[0,1]
for _ in range(100):F.append(F[-2]+F[-1])
stat=[0]*8
for r in range(2,7):
 for w in range(1,r):
    n=2*r+w+1
    sums=[0]
    for i in range(n):
        k=(1<<(3*(i%r)))+(1<<(3*(r+i%(r+1))))
        sums += [a+k for a in sums]
    table=defaultdict(lambda:[[],[]])
    for b,h in enumerate(sums): table[h][b>>(2*r)&1].append(b>>(2*r+1))
    # cache identical pair of high-word languages
    patterns={(tuple(x),tuple(y)) for x,y in table.values()}
    for p0,p1 in patterns:
        phase=[list(map(lambda c:bits(c,w),words)) for words in (p0,p1)]
        m=sum(map(len,phase))
        for words in phase:
            freq=Counter(tuple(x-y for x,y in zip(a,b)) for a in words for b in words if a!=b)
            for d,k in freq.items():
                assert all(a==0 or a!=b for a,b in zip(d,d[1:]))
                f=prod(s+1 for nz,s in runs(tuple(bool(j) for j in d)) if nz)
                assert k*f<=len(words)
                stat[3]+=1
        freq=Counter(tuple(x-y for x,y in zip(a,b)) for a in phase[1] for b in phase[0])
        for d,k in freq.items():
            assert k==1 and set(d)<={0,1}
            s=sum((l-1)//2 for _,l in runs(d))
            assert 2**s<=m*m
            assert 4*prod(F[l] for _,l in runs(d))<=m*m
            a,b=next((a,b) for a in phase[1] for b in phase[0] if tuple(x-y for x,y in zip(a,b))==d)
            def flip(b,j):
                v=list(b);v[j]=1-v[j]
                return tuple(v)
            assigned=[set(),set()]
            for j in range(1,w-1):
                if d[j-1]!=d[j] or d[j]!=d[j+1]:continue
                ph=next(ph for ph,base in enumerate([b,a]) if flip(base,j) in phase[ph])
                assigned[ph].add(j)
                stat[7]+=1
            counts=[]
            for ph,base in enumerate([b,a]):
                basis=assigned[ph];nface=0
                for subset in range(1<<w):
                    if subset&(subset>>1) or any((subset>>j)&1 and j not in basis for j in range(w)):continue
                    word=tuple(bit^(subset>>j&1) for j,bit in enumerate(base))
                    assert word in phase[ph]
                    nface+=1
                    stat[6]+=1
                counts.append(nface)
            assert prod(counts)>=prod(F[l] for _,l in runs(d))
            stat[4]+=1
        stat[5]+=len(p0)*len(p1)
    stat[0]+=len(sums);stat[1]+=len(table);stat[2]+=len(patterns)
print(stat)
import math
rho=(1+math.sqrt(5+2*math.sqrt(2)))/2
print('rho and kappa',rho,(1-math.log2(rho))/3,(1-math.log2(1.9))/3,1+1/1.9+2*math.log(1-1/1.9))

from scipy.optimize import brentq
z=brentq(lambda x:sum(x**j/sqrt(F[j]) for j in range(1,100))-1,.5,.6); zs=brentq(lambda x:1+x+2*math.log1p(-x),.5,.6); print('roots, growth and uniform kappa',z,zs,1/z,1/zs,(1-math.log2(max(1/z,1/zs)))/3)
