"""Certify the minimum number of dependent Lehmer powers on exponents 0 through 2048."""
from math import isqrt, log, log2

p, M = 65521, 2048
assert all(p % d for d in range(2, isqrt(p) + 1))
pol = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
v = [1] + [0]*9
cols = []
for j in range(M+1):
    cols.append(v[1:])  # Quotient by the constant vector.
    v = [((v[i-1] if i else 0) - pol[i]*v[-1]) % p for i in range(10)]

for a in range(1, M-1):
    u = cols[a]
    pivot = next(i for i,t in enumerate(u) if t)
    t = pow(u[pivot], -1, p)
    u = [x*t % p for x in u]
    seen = set()
    for b in range(a+1, M+1):
        w = cols[b]
        h = [(w[i]-w[pivot]*u[i]) % p for i in range(9) if i!=pivot]
        first = next((x for x in h if x), None)
        assert first is not None, (a,b)
        t = pow(first,-1,p)
        key = tuple(x*t % p for x in h)
        assert key not in seen, (a,b)
        seen.add(key)
print('All four-site sets independent modulo',p,'after translating the first exponent to 0, through',M)
coeff = [0]*13
for i,x in enumerate(pol):
    for j,y in enumerate([1,-1,1]):
        coeff[i+j] += x*y
assert [(i,x) for i,x in enumerate(coeff) if x] == [(0,1),(5,-1),(6,-1),(7,-1),(12,1)]
print('Minimum dependent support = 5')
beta=1.1762808182599176
C=1+beta/(beta-1)**2
for m in [M,M+1]:
    exponent=log2(beta)+(log(C)+8*log(m))/(m*log(2))
    print('length',m,'one-block exponent upper bound',exponent)
