import math
from collections import Counter

def isprime(p):
    return p>1 and all(p%j for j in range(2,math.isqrt(p)+1))

def shortest(p,y):
    words={0:0}
    power=1
    for n in range(1,p.bit_length()+2):
        more={}
        for v,w in words.items():
            z=(v+power)%p
            nw=w+(1<<(n-1))
            if z in words:
                bw=words[z]
                result=[((nw>>i)&1)-((bw>>i)&1) for i in range(n)]
                assert result[0] and result[-1]
                return result
            more[z]=nw
        words.update(more)
        power=power*y%p
    assert False

def bool_firsts(p,y,L):
    full=(1<<p)-1
    def rotate(v,q):
        q=q%p
        return ((v<<q)&full)|(v>>(p-q))
    current=1
    step=1
    a=[]
    for j in range(L):
        arrival=current|rotate(current,step)|rotate(current,-step)
        a.append(bool(arrival&1))
        current=arrival&~1
        step=step*y%p
    return a

def strict(word,p,y):
    a=0
    power=1
    for i,v in enumerate(word,1):
        assert v in (-1,0,1)
        a=(a+power*v)%p
        if (a==0)!=(i==len(word)):return False
        power=power*y%p
    return True

def splice(a,b):
    eps=-a[-1]*b[0]
    assert a[-1]+eps*b[0]==0
    return a[:-1]+[0]+[eps*t for t in b[1:]]

def coeffs(p,y,L):
    # Independent weighted affine killed kernel started at zero, counting 4^j digit pair outcomes.
    D={0:1}
    f=[]
    for j in range(L):
        nD={}
        for k,t in D.items():
            u=k*y%p
            for i,m in ((-1,1),(0,2),(1,1)):
                h=(u+i)%p
                nD[h]=nD.get(h,0)+m*t
        f.append(nD.pop(0,0))
        D=nD
    return f

def examine(p,y,exact=False):
    U=shortest(p,y)
    a=len(U)-1
    if a<7:return
    V=shortest(p,y*y%p)
    V=[v for x in V for v in (x,0)][:-1]
    b=len(V)-1
    assert b>=a
    assert strict(U,p,y) and strict(V,p,y)
    generators=[]
    for k in range(b-a+1,b+1):
        if k%2==0: continue
        X=V+[0]*k
        for i,v in enumerate(V):
            X[k+i]+=v
        assert strict(X,p,y)
        generators.append(X)
    exp={0:[]}
    for j in range(3):
        more=dict(exp)
        for r,parts in exp.items():
            for i,W in enumerate(generators):
                h=(r+len(W)-1)%a
                if h not in more:more[h]=parts+[i]
        exp=more
    assert len(exp)==a
    Lmax=6*b+2*a
    hit=bool_firsts(p,y,Lmax+1)
    assert hit[0] and hit[a] and not any(hit[1:a])
    for L in range(6*b,Lmax+1):
        parts=[generators[i] for i in exp[L%a]]
        t=L-sum(len(w)-1 for w in parts)
        assert t>=0 and t%a==0
        parts.extend([U]*(t//a))
        W=parts[0]
        for Z in parts[1:]:W=splice(W,Z)
        assert len(W)==L+1 and strict(W,p,y) and hit[L]
    if exact:
        counts=coeffs(p,y,Lmax+1)
        assert [bool(c) for c in counts]==hit
        report=(counts[a],counts[a+1],counts[a+2],counts[6*b],Lmax+1)
    else:report=()
    return a,b,len(generators),a*2+1,tuple(i+1 for i,h in enumerate(hit[a+1:3*a+2],a+1) if not h),report

if __name__=='__main__':
    cases=Counter()
    gen=target=early=0
    samples=[]
    for p in [127,131,137,151,191,193,223,251,257,383,509,521,601,727,1009,1201,2003,3001,4001,9973,10009,16411]:
        for y in sorted({2,3,5,6,7,10,17,21,29,37,63,95,127,193,253,512}|{(j*811+27)%(p-1)+1 for j in range(12)}):
            if not 1<y<p or any(pow(y,k,p)==1 for k in range(1,math.ceil(p**(1/3))+1)):continue
            d=examine(p,y)
            if not d:continue
            a,b,h,t,z,_=d
            gen+=h
            target+=t
            cases[a]+=1
            if z:
                early+=1
                if len(samples)<12:samples.append((p,y,a,b,z[:5]))
    print('marks,by-degree,generators,direct-spliced-targets,nearby-gaps',sum(cases.values()),sorted(cases.items()),gen,target,early)
    print('gaps',samples)
    for p,y in [(257,2),(521,2),(1009,2),(2003,2),(1201,3)]+[(x[0],x[1]) for x in samples[:2]]:
        z=examine(p,y,True)
        if z:
            a,b,_,_,g,c=z
            print('weighted',p,y,'a,b,gaps',a,b,g,'small nums',c[:3],'end6b digits',len(str(c[3])),'tested widths',c[-1])
