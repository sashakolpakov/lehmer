from fractions import Fraction
from collections import Counter
from math import isqrt
checks = cycle_cases = 0
for p in range(3,120,2):
    if any(p%d == 0 for d in range(2,1+isqrt(p))): continue
    for y in range(2,p):
        indices = set(range(1,p))
        cycles = []
        while indices:
            cycle = [indices.pop()]
            while (x:=y*cycle[-1]%p) != cycle[0]:
                indices.remove(x)
                cycle.append(x)
            cycles.append(cycle)
        q=len(cycles[0])
        fm,f=1,1
        S=[{0},{0,1}]
        for j in range(2,9):
            S.append(S[-1]|{(s+pow(y,j-1,p))%p for s in S[-2]})
        F=[0,1]
        for _ in range(11): F.append(F[-1]+F[-2])
        for w in range(1,9):
            D=Counter(sum(pow(y,j,p) for j in range(w+1) if m >> j & 1)%p for m in range(1<<(w+1)) if not m & (m>>1))
            excess=sum(c*(c-1) for c in D.values())
            E=S[w]-{0}
            spectrum=[]
            full=False
            for orbit in cycles:
                if all(x in E for x in orbit):
                    full=True
                    spectrum.extend(Fraction(min(2*i,2*(q-i)),q) for i in range(q))
                    continue
                j=next(i for i,x in enumerate(orbit) if x not in E)
                l=0
                for x in orbit[j+1:]+orbit[:j+1]:
                    if x in E:
                        l+=1
                    else:
                        spectrum.extend(Fraction(i,l+1) for i in range(1,l+1))
                        l=0
            assert len(spectrum)==len(E)
            f0,f1=1,1
            for t in range(1,min(w,q//2-1)+1):
                h=t+1
                K=sum(Fraction(1,2*h)<v<=Fraction(1,h) for v in spectrum)
                formal=sum(F[w+2-j*h] for j in range(1,(w+1)//h+1,2))
                native=set(m for m in range(1,1<<w) if not m&(m>>1))
                native_K=0
                for m in native:
                    if m % 2:
                        l=w-m.bit_length()+1
                        native_K+=sum(Fraction(1,2*h)<Fraction(i,l+1)<=Fraction(1,h) for i in range(1,l+1))
                assert native_K==formal,(w,t,native_K,formal)
                assert abs(formal-K)<=4*excess,(p,y,w,t)
                assert len(S[w-t+1])-1 <= 4*h*K <= 4*h*len(E)
                assert len(S[w]) <= len(S[w-t+1])*f1
                f0,f1=f1,f0+f1
                checks+=1
                cycle_cases+=full
print(f'{checks} interval counts; {cycle_cases} include a fully occupied cycle')
