import sys, time
from pathlib import Path
from flint import fmpz, fmpz_mod_poly_ctx
k, s = map(int, sys.argv[1:])
p = fmpz(k) * 2**s + 1
w = next(a for a in range(2,128) if fmpz(a).jacobi(p)==-1)
assert pow(fmpz(w), (p-1)//2, p) == p-1
ctx = fmpz_mod_poly_ctx(p)
T = ctx([0,1])
qpoly = ctx([3,4,-5,-5,1,1])
g = (T.pow_mod(p,qpoly)-T).gcd(qpoly)
print(k,s,'roots of trace:',g.degree(),flush=True)
fac = __import__('sympy').factorint(k)
def linear_roots(f):
    if f.degree()<1: return
    if f.degree()==1:
        yield int(-f[0]/f[1]); return
    for j in range(1,200):
        sep=((T+j).pow_mod((p-1)//2,f)-1).gcd(f)
        if 0<sep.degree()<f.degree():
            yield from linear_roots(sep); yield from linear_roots(f//sep); return
    raise RuntimeError("splitting sequence exhausted")
for t in linear_roots(g):
    v = (fmpz(int(t))**2-4)%p
    if v.jacobi(p)!=1: continue
    c = next(a for a in range(128) if (a*a-v).jacobi(p)==-1)
    quadratic = ctx([-(c*c-v),0,1])
    z = (T+c).pow_mod((p+1)//2,quadratic)
    assert z.degree()==0
    sqrt = fmpz(int(z[0]))
    assert sqrt*sqrt%p==v
    x = (fmpz(int(t))+sqrt)*((p+1)//2)%p
    m = p-1
    for l in [2,*fac]:
        while m%l==0 and pow(x, m//l, p)==1: m //= l
    n = int(p).bit_length()-1
    print(k,s,'order index',int((p-1)//m),'bits',n,'base',w,flush=True)
    dst=Path.cwd()/f'lehmer-order-witness-{k}-{s}-{int((p-1)//m)}.hex'
    dst.write_text(format(int(x),'x')+'\n')
