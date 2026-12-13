import sympy as s
from sympy.polys.matrices import DomainMatrix
from collections import Counter
from math import gcd
u,x=s.symbols('u x')
ps=set()
for f in (u**2-u-1,u**2-3*u+1,u**3-u-1):
    for b in (1,2,3,4):
        for h in (1,2,3,4,6):
            ch=s.Poly(s.cyclotomic_poly(h,u),u)
            g=sum(ch.nth(j)*x**(b*j)*u**(ch.degree()-j) for j in range(ch.degree()+1))
            r=s.resultant(f,g,u)
            for P,_ in s.factor_list(r,x)[1]:
                d=s.degree(P,x)
                if d<=16: ps.add(P)
ct=Counter()
for P in sorted(ps,key=str):
    F=s.Poly(P,x)
    assert F.is_irreducible and abs(F.nth(0))==1
    d=F.degree()
    pp=[(1,)+(0,)*(d-1)]
    low=[int(F.nth(i)) for i in range(d)]
    def power(i):
        while len(pp)<=i:
            a=pp[-1]; pp.append(tuple(v-a[-1]*b for v,b in zip((0,)+a[:-1],low)))
        return pp[i]
    def pdeg(k):
        # A modular independent minor is conclusive; compute the degree over Q for the upper endpoint also.
        # Newton's identities, applied to power sums of the d conjugates of alpha^k, give its characteristic
        # polynomial; removing repeated factors then gives its Q-degree because P is irreducible.
        tr=[s.Add(*(power(k*j+i)[i] for i in range(d))) for j in range(1,d+1)]
        co=[s.S.One]
        for i in range(1,d+1): co.append(-sum(co[i-j]*tr[j-1] for j in range(1,i+1))/i)
        return s.Poly.from_list(co,x).sqf_part().degree()
    k=3; it=1
    while True:
        f=pdeg(k); e=d//f
        assert d==f*e and 3*e%k==0
        if k==3*e: break
        k=3*e; it+=1
        assert k<=3*d
    g=pdeg(gcd(k,2))
    assert d//g in (1,2)
    two=d//g==2
    if two:
        assert e%2==0
        B=list(range(0,e,2))+list(range(e+1,2*e,2))
    else: B=list(range(0,2*e,2))
    assert len(B)==e and len(set(B))==e
    ct['labels']+=1; ct['e>1']+=int(e>1); ct['e_even']+=int(e%2==0); ct['index2']+=int(two); ct['iterations>=3']+=int(it>=3); ct['degree'+str(d)]+=1
    for z in range(k):
        V=sorted((b+z)%k for b in B)
        assert all(v1-v0>=2 for v0,v1 in zip(V,V[1:]+[V[0]+k]))
        # Rows are powers B+k*[0,f) written in the native integral power basis.
        rows=[[a%1000003 for a in power(v+k*j)] for v in V for j in range(f)]
        sp=s.GF(1000003)
        mat=DomainMatrix.from_list(rows,sp)
        assert mat.rank()==d
        ct['translated ranks/gaps']+=1
    for m in range(1,2*k+2):
        sums=[sum((i-z)%k in B for i in range(m)) for z in range(k)]
        assert max(sums)*3>=m and sum(sums)==e*m
        ct['widths']+=1
        ct['index2 widths']+=int(two)
    if two and ct['index2']<=2: print('index two',str(P),d,k,e)
print(dict(ct))
