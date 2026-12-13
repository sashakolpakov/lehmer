from fractions import Fraction
from itertools import product

polynomials = [(-1,), (1,), (-1, -1), (1, -3), (1, 0), (-1, -1, 0), (1, -1, -1, -1)]
tests = 0
fine_tests = 0
min_degree, max_degree = 1, 4
for poly in polynomials:
    d = len(poly)
    zero = (0,) * d
    one = (1,) + zero[1:]
    widths = range(d, min(d + 4, 8) + 1) if d < 4 else [4, 5, 6]
    for n in widths:
        powers, x = [], one
        for i in range(n):
            powers.append(x)
            x = tuple((x[j-1] if j else 0) - x[-1]*poly[j] for j in range(d))
        counts = {}
        def count(a):
            if a not in counts:
                s={zero}
                for y in powers:
                    shifts = [tuple(v*j for v in y) for j in range(a+1)]
                    s={tuple(u+v for u,v in zip(z,b)) for b in shifts for z in s}
                counts[a]=len(s)
            return counts[a]
        K=count(1)
        blocks=n//d
        # Isolate K^(-1/(bd)) by exact dyadic bisection;
        # comparison against the upper endpoint certifies the inequality.
        lo,hi=Fraction(0),Fraction(1)
        for _ in range(70):
            mid=(lo+hi)/2
            val=K*mid**(blocks*d)
            if val==1:
                lo=hi=mid
                break
            if val<1: lo=mid
            else: hi=mid
        for a,t in product([1,2], [2,3]):
            for h in range(t):
                v=t*a+h
                if d==4 and v>5: continue
                factor=h+1+(t-1-h)*max(hi, Fraction(a,a+1))
                assert count(v)>=count(a)*factor**d
                tests+=1
        for a in [1,2,3]:
            assert Fraction(count(a+1),count(a))**a >= (1+hi)**d
            fine_tests+=1
print(tests, 'certified cap comparisons;', fine_tests, 'certified consecutive-cap comparisons')
