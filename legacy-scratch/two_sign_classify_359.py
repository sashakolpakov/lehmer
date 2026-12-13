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
def rmul(a,f):
    c=a[-1]; d=len(a)
    return tuple(([0]+list(a[:-1]))[i]-c*f[-(i+1)] for i in range(d))
def trin(f,N=50):
    d=len(f)-1; v=(1,)+(0,)*(d-1); t=[v]
    for k in range(N): t.append(rmul(t[-1],f))
    for m in range(1,N+1):
        for n in range(1,m):
            for eps,sgn in product((1,-1),repeat=2):
                if all(y+eps*x+(sgn if i==0 else 0)==0 for i,(x,y) in enumerate(zip(t[n],t[m]))):
                    return m,n,eps,sgn
for d in range(2,7):
    for p in catalogue(d):
        pol=s.Poly.from_list(p,gens=T)
        if not pol.is_irreducible or pol.is_cyclotomic:continue
        if c:=trin(p):continue
        absrs=[abs(complex(r)) for r in pol.nroots()]
        import math
        m=math.prod(max(1,r) for r in absrs)
        print(pol.as_expr(),round(m,7), [r for r in pol.nroots() if abs(complex(r).imag)<1e-10],flush=True)
