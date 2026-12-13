from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod
from functools import lru_cache
import sympy as s

t=s.Symbol('t')
labels=set()
for tape in product([-1,0,1],repeat=4):
    if not any(tape): continue
    poly=s.Poly(sum(b*t**i for i,b in enumerate(tape)),t)
    for P,_ in s.factor_list(poly)[1]:
        if P.eval(0) and not P.is_cyclotomic: labels.add(P.monic().as_expr())
primes=list(s.primerange(5,96))
tests=norms=multi=0
for poly in sorted(labels,key=str):
    p0=s.Poly(poly,t); d=p0.degree()
    roots={(p,y) for p in primes for y in range(1,p) if p0.eval(y)%p==0}
    def mul(a,b):
        c=[0]*(2*d-1)
        for i,v in enumerate(a):
            for j,u in enumerate(b): c[i+j]+=v*u
        for i in reversed(range(d,len(c))):
            for j in range(d): c[i-d+j]-=c[i]*int(p0.nth(j))
        return tuple(c[:d])
    basis=[tuple(int(i==j) for j in range(d)) for i in range(d)]
    T=mul(basis[0],tuple(int(p0.rem(s.Poly(0,t)).nth(i))*0 for i in range(d))) if False else tuple(int(s.Poly(t,t).rem(p0).nth(i)) for i in range(d))
    powers=[basis[0]]
    for m in range(1,9): powers.append(mul(powers[-1],T))
    @lru_cache(None)
    def factor_guard(a):
        global norms,multi
        norms+=1
        norm=abs(int(s.det(s.Matrix([mul(a,e) for e in basis]))))
        assert norm
        div=1
        for p in primes:
            k=sum(1 for pr,y in roots if pr==p and sum(c*pow(y,i,p) for i,c in enumerate(a))%p==0)
            multi+=int(k>1)
            div*=p**k
        assert norm%div==0
    for m in range(1,9):
        ordinary=Counter()
        hard=Counter()
        for word in product([0,1], repeat=m):
            v=tuple(sum(b*powers[j][i] for j,b in enumerate(word)) for i in range(d))
            ordinary[v]+=1
            if all(x*y==0 for x,y in zip(word,word[1:])): hard[v]+=1
        for native in (ordinary,hard,{v:1 for v in ordinary},{v:1 for v in hard}):
            nc=sum(a*a for a in native.values())
            ds=Counter()
            for i,(v,r) in enumerate(native.items()):
                for w,h in list(native.items())[i+1:]:
                    a=tuple(vv-ww for vv,ww in zip(v,w))
                    ds[a]+=2*r*h
            for a in ds: factor_guard(a)
            for p,y in roots:
                mod=Counter()
                for v,r in native.items(): mod[sum(c*pow(y,i,p) for i,c in enumerate(v))%p]+=r
                extra=sum(h*h for h in mod.values())-nc
                pred=sum(k for a,k in ds.items() if sum(c*pow(y,i,p) for i,c in enumerate(a))%p==0)
                assert extra==pred
                tests+=1
print(len(labels),tests,norms,multi)
