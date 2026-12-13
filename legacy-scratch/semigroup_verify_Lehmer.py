from fractions import Fraction
from itertools import combinations
from collections import defaultdict,Counter
from math import prod
def power_words(degree,polynomial,length,offset=0):
    power=(1,)+(0,)*(degree-1); values=[(0,)*degree]
    for j in range(offset+length):
        if j>=offset:
            values+=[tuple(x+y for x,y in zip(v,power)) for v in values]
        power=tuple(x-polynomial[i]*power[-1] for i,x in enumerate((0,)+power[:-1]))
    return values
def lehmer_check():
    weights={7752:1,7176:-1,6152:1,7681:-1,3808:-1,7179:1,6155:-1,
             3552:1,480:-1,3528:-1,2504:1,3784:1,3720:-1,65586:-1}
    poly=(1,1,0,-1,-1,-1,-1,-1,0,1,1)
    lo=power_words(10,poly,12)
    hi=power_words(10,poly,11,offset=12)
    low_groups=defaultdict(list)
    for b,v in enumerate(lo):low_groups[v].append(b)
    coeff=Counter();rhs=Fraction();budget=0
    lower,upper=Fraction(1176,1000),Fraction(1177,1000)
    assert sum(y*lower**j for j,y in enumerate(poly))<0<sum(y*upper**j for j,y in enumerate(poly))
    for b,c in weights.items():
        assert sum(upper**j for j in range(23) if b>>j&1)<lower**23
        target=tuple(x+y for x,y in zip(lo[b%4096],hi[b//4096]))
        F=[(k<<12)+a for k,h in enumerate(hi)
           for a in low_groups.get(tuple(y-x for x,y in zip(h,target)),())]
        masks=[]
        for m in sorted((w^b for w in F if w!=b),key=int.bit_count):
            if not any((m&s)==s for s in masks):masks.append(m)
        signs={s:1 if (b&s)<(s^(b&s)) else -1 for s in masks}
        for k in range(2,len(masks)+1,2):
            for S in combinations(sorted(masks),k):
                coeff[S]+=c*prod(signs[s] for s in S)
        term=2**len(masks)
        rhs+=c*(Fraction(term,len(F))-1);budget+=abs(c)*term
        print(b,c,len(F),len(masks))
    print(rhs,budget, list((s,v) for s,v in coeff.items() if v))
if __name__=='__main__':lehmer_check()
