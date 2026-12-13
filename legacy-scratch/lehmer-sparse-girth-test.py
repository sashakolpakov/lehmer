from collections import Counter
from math import factorial,gcd,isqrt,log

def prime(p):
    return p>1 and all(p%i for i in range(2,isqrt(p)+1))
def order(p,y):
    q=1
    a=y
    while a!=1:
        q+=1
        a=(a*y)%p
    return q
def binary(p,y,n):
    a=Counter({0:1})
    for i in range(n):
        v=pow(y,i,p)
        a+=Counter({(u+v)%p:h for u,h in a.items()})
    return -log(sum(v*v for v in a.values())/4**n)
def prefix(p,y,n,B):
    A={0}
    for i in range(n):
        v=pow(y,i,p)
        d=min(B,p-1)+1
        if len(A)*(B+1)>p:return i
        C={(a+b*v)%p for a in A for b in range(d)}
        if len(C)!=len(A)*(B+1):return i
        A=C
    return n
def hosts(p,y,n):
    a={1:1,p-1:1}
    best=[]
    for m in range(1,n):
        v=pow(y,m,p)
        if (-v)%p in a:
            best.append((m,1+a[(-v)%p]))
        b=a.copy()
        for u,h in a.items():
            for w in ((u+v)%p,(u-v)%p):
                if w not in b or b[w]>h+1:b[w]=h+1
        a=b
    return best
def run(p,ys):
    out=[]
    n=p.bit_length()-1
    for y in ys:
        if order(p,y)**3<=p:continue
        hs=hosts(p,y,n)
        if not hs:continue
        E=binary(p,y,n)
        for B in (1,2,4,8):
            u=prefix(p,y,n,B)
            if not u:continue
            J=u*log(B+1)/log(8*B*u)
            for m,s in hs:
                R=max(1,m/J)
                lower=max(1/(factorial(s)*R),1/(R*max(s,R*log(2*R)**2)))
                out.append((E/(n*lower),p,y,n,B,u,m,s,E))
    return out
results=[]
for p in range(3,252):
    if prime(p):results.extend(run(p,range(1,p)))
results.extend(run(10009,[7076]))
print(len(results),len(set((row[1], row[2]) for row in results)),min(results))
print('example', [row for row in results if row[1]==10009 and row[4] in (1,4)][:5])
