from collections import Counter
from functools import lru_cache
from itertools import product,combinations_with_replacement
from fractions import Fraction
from math import factorial,comb
from pathlib import Path
import sympy as sp
src=Path(__file__).resolve().with_name('lehmer-stages-fixedpoints-check.py').read_text()
exec(src[:src.index('def check(')])
t=sp.symbols('t')

def tutte_beta(occ,adj):
    # Coeff of x of chromatic polynomial = Möbius sum over independent set partitions.
    r=len(occ)
    neighbor=[sum((1<<k) for k in range(r) if k!=i and (adj[at] >> occ[k])&1) for i,at in enumerate(occ)]
    S=[False]*(1<<r);S[0]=True
    for m in range(1,1<<r):
        i=(m&-m).bit_length()-1
        S[m]=S[m^(1<<i)] and (neighbor[i]&m)==0
    @lru_cache(None)
    def pol(m):
        if not m:return (1,)+(0,)*r
        b=m&-m
        s=m
        vals=[0]*(r+1)
        while s:
            if s&b and S[s]:
                sub=pol(m^s)
                for j in range(r):vals[j+1]+=sub[j]
            s=(s-1)&m
        return vals
    ps=pol((1<<r)-1)
    return (-1)**(r-1)*sum(v*(-1)**(j-1)*factorial(j-1) for j,v in enumerate(ps) if j and v)

def moment_test(p,y,n):
    D=layered(p,y,n);total=sum(D);T=2**n
    z=pow(1-pow(y,n,p),-1,p)
    tapes=[]
    for w in range(T):
        bits=[(w>>j)&1 for j in range(n)]
        a=0
        for b in bits:a=(a*y+b)%p
        a=a*z%p; pts=[]
        for b in bits:pts.append(a);a=(a*y+b)%p
        tapes.append(pts)
    counts=list(Counter(P[0] for P in tapes).values());L=max(counts)
    adj=[sum(1<<k for k,B in enumerate(tapes) if any(a==b for a,b in zip(A,B))) for A in tapes]
    A=[(-1)**j*T**j*sum(c*comb(s,j) for s,c in enumerate(D) if s>=j)//total for j in range(len(D))]
    while not A[-1]:A.pop()
    H=[0];mayer=pgftests=0
    for r in range(1,23):
        Q=sum(H[j]*A[r-j] for j in range(1,r) if r-j<len(A)) + (r*A[r] if r<len(A) else 0)
        H.append(-Q)
        if r<2:continue
        C=sum(N**r for N in counts)
        assert C<=H[-1] and factorial(r-1)*H[-1]<=r**(r-2)*n**(r-1)*C
        if r<=min(5,7-n):
            v=0
            for occ in combinations_with_replacement(range(T),r):
                mult=factorial(r)
                for k in Counter(occ).values():mult//=factorial(k)
                v+=mult*tutte_beta(occ,adj)
                mayer+=1
            assert v==factorial(r-1)*H[-1]
        pgftests+=1
    F=sp.Poly.from_list(A[::-1],t)
    # Polynomial in t/T. All assertions exact: isolate real roots and count interior complex zeros.
    wd=sp.Rational((n-1)**(n-1),n**n*L) if n>1 else sp.Rational(1,L)
    wu=sp.Rational(1,L)
    assert not F.count_roots(0,wd-sp.Rational(1,10**20))
    assert F.count_roots(0,wu)>0
    nr=F.degree()-sum(k for _,k in F.intervals())
    factors=[(str(q.as_expr()),k) for q,k in F.factor_list()[1]]
    return total,pgftests,mayer,nr,T,counts,factors

sz=pg=ma=nonreal=0;examples=[]
for p,N in ((3,4),(5,4),(7,3),(11,2)):
 for y in range(2,p):
  for n in range(1,N+1):
   if pow(y,n,p)==1:continue
   total,c,r,nr,T,co,fs=moment_test(p,y,n)
   sz+=total;pg+=c;ma+=r;nonreal+=bool(nr)
   if nr or ((p,y,n) in ((3,2,3),(5,2,3),(5,3,3),(7,3,3),(11,9,2))):
    examples.append((p,y,n,nr,T,co,fs))
print('map sequences',sz,'cumulant bounds',pg,'Tutte tuples',ma,'nonreal',nonreal)
print(examples[:12])
