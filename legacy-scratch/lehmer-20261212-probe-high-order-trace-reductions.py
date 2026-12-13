from flint import arb, ctx, fmpz_mod_poly_ctx
from time import monotonic
import sys
def run(k,n):
 ctx.prec=n+192
 if k=='pi' or k=='e':
  c,off=(arb.pi(),929484) if k=='pi' else (arb(1).exp(),15705020)
  p=(1<<n)-(1<<(n-64))-1+((int((c*(1<<(n-130))).floor().unique_fmpz())+off)<<64)
 else:
  k=int(k); p=(k<<n)+1
 ring=fmpz_mod_poly_ctx(p); x=ring.gen(); f=ring([1,1,0,-1,-1,-1,-1,-1,0,1,1])
 t=monotonic(); a=x.pow_mod((p-1)//2,f); pos=f.gcd(a-1); neg=f.gcd(a+1)
 if isinstance(k,int):
  small=f.gcd(x.pow_mod(k*(1<<(n//3)),f)-1)
  print(k,n,'linear positive/negative, order>2^floor(n/3)',pos.degree(),neg.degree(),(pos//pos.gcd(small)).degree(),(neg//neg.gcd(small)).degree(),'time',monotonic()-t,flush=True)
 else:
  print(k,n,'linear square/nonsquare',pos.degree(),neg.degree(),'time',monotonic()-t,flush=True)
run(sys.argv[1],int(sys.argv[2]))
