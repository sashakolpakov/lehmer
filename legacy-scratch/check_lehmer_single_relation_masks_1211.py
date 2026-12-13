from itertools import product
from flint import fmpz_poly

def shared_noncyclotomic(sites):
    seen=set()
    for row in product((-1, 0, 1), repeat=len(sites)):
        occupied=[(i,c) for i,c in zip(sites,row) if c]
        if len(occupied)<2 or occupied[-1][1]<0:
            continue
        a=occupied[0][0]
        v=[0]*(occupied[-1][0]-a+1)
        for i,c in occupied:
            v[i-a]=c
        for fac, mult in fmpz_poly(v).factor()[1]:
            if fac.is_cyclotomic():
                continue
            key=tuple(int(c) for c in fac.coeffs())
            if key in seen:
                return True
            seen.add(key)
    return False

sites=[0,1,3]
while len(sites)<7:
    i=sites[-1]+1
    while shared_noncyclotomic(sites+[i]):
        i+=1
    sites.append(i)
    print('checked',sites,flush=True)
