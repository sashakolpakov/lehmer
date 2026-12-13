from math import comb
from fractions import Fraction
from itertools import product
from collections import Counter
import sympy as s
T=s.symbols('t')
g=Fraction(3,2)
def graeffe(p):
    f=p[::-1]; d=len(f)-1; a=f[::2]; b=f[1::2]
    h=[0]*(d+1)
    for i,c in enumerate(a):
        for j,e in enumerate(a): h[i+j]+=c*e
    for i,c in enumerate(b):
        for j,e in enumerate(b): h[i+j+1]-=c*e
    return [i*(-1)**d for i in reversed(h)]
def catalogue(d):
    lim=[0]+[int(d-2+g**k+g**-k) for k in range(1,17)]
    def check(a):
        pp=[0]
        for k in range(1,len(lim)):
            q=-sum(a[i]*pp[k-i] for i in range(1,min(k,d+1)))-(k*a[k] if k<=d else 0)
            if abs(q)>lim[k]: return False
            pp.append(q)
        return True
    def visit(a,ps):
        k=len(a); v=sum(a[i]*ps[k-i] for i in range(1,k))
        for c in ([1,-1] if k==d else range((-lim[k]-v+k-1)//k,(lim[k]-v)//k+1)):
            p=a+[c]; q=-v-k*c
            if abs(q)>lim[k]: continue
            if k<d: yield from visit(p,ps+[q]); continue
            if not check(p) or not check([x*c for x in p[::-1]]): continue
            f=p
            for r in range(1,8):
                f=graeffe(f); m=1<<r
                if any(abs(y)*2**m>comb(d,i)*3**m for i,y in enumerate(f)):break
            else: yield p
    yield from visit([1],[0])
for d in range(2,7):
    pols=[]
    for p in catalogue(d):
        pol=s.Poly.from_list(p,gens=T)
        if not pol.is_irreducible or pol.is_cyclotomic:continue
        pols.append(str(pol.as_expr()))
    print(d,len(pols)); print(*pols,sep='\n')
