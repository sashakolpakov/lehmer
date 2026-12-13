from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb
from sympy import Poly, ZZ, primerange, symbols

num_marks = num_ranges = sentinel = 0
examples = []
for p in primerange(5, 180):
    n = p.bit_length()-1
    for y in range(1, p):
        a = 1
        freq = [0]*p
        words = tuple(product((0,1), repeat=n))
        vals = [sum(d*pow(y,i,p) for i,d in enumerate(w))%p for w in words]
        canon = {}
        for w,val in zip(words,vals):
            freq[val] += 1
            canon.setdefault(val,w)
        dcount = Counter(min((v-u)%p,(u-v)%p) for v in vals for u in vals)
        c=dcount[0]
        near=sum(dcount[i] for i in range(n+1))
        total=4**n
        assert near <= (2*n+1)*c
        acc=0
        tstar=p
        for t in range(n+1,(p+1)//2):
            acc+=dcount[t]
            if acc>=c and tstar==p: tstar=t
            m=(p+t)//(t+1)
            assert m*(acc+(2*n+1)*c)>=total
            num_ranges+=1
        assert tstar*total <= 8*(n+1)*p*c
        rank_cert = (total//c).bit_length()-1
        assert len(canon)<=sum(comb(n,i) for i in range(rank_cert+1))
        num_marks+=1
        sentinel += tstar==p
        if (p,y) in ((31,1),(31,2),(31,5),(127,17),(127,2)):
            examples.append((p,y,len(canon),Fraction(c,total),tstar))
print(num_marks,num_ranges,sentinel,examples)

x=symbols('x')
n=3
words=list(product(range(-1,2),repeat=n))
def poly(w):return Poly.from_list(list(reversed(w)),x,domain=ZZ)
rescount=incidences=0
for w in words:
    if not any(w): continue
    f=poly(w)
    while f.TC()==0: f=f.exquo(Poly(x,x))
    for v in words:
        g=poly(v)
        for u in (-7,-6,-5,-4,4,5,6,7):
            R=int(f.resultant(g-u))
            assert R
            rescount+=1
            for p in (11,13):
                for y in range(1,p):
                    fv=sum(a*pow(y,i,p) for i,a in enumerate(w))
                    gv=sum(a*pow(y,i,p) for i,a in enumerate(v))
                    if fv%p==0 and (gv-u)%p==0:
                        assert R%p==0; incidences+=1
print(rescount,incidences)
