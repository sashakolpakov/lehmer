from pathlib import Path
exec(open(Path(__file__).resolve().with_name('issue359-search-parity-qr-fast.py')).read().split('def test(p):')[0])
from functools import lru_cache
@lru_cache(None)
def mf(pr,q):
 v=np.array([math.comb(2*q,q+i)**2/math.comb(4*q,2*q) for i in range(-q,q+1)]);return np.maximum(0,v@np.cos(2*np.pi*np.outer(np.arange(-q,q+1),np.arange(pr))/pr))
def tryit(p):
 if not any(p[1::2]):return
 d=len(p)-1;G=np.correlate(p,p,'full')[d:];sj=np.diag(np.linalg.cholesky(G[abs(np.arange(d)[:,None]-np.arange(d)[None,:])]))
 qr=2*d*B-logD(tau[:,None]/sj[None,:]).sum(axis=1)
 rg=2*d*logDs-logD(sig[:,None]/sj[None,:]).sum(axis=1)
 score=np.maximum(qr,rg)-d*B2
 for prime in [2,3,5,7,11,13,17,19,23,31,37,43,53,61,73,83,97]:
  if min(score)>math.log(prime):continue
  for y in range(1,prime):
   def ev(a):return sum(t*pow(y,i,prime) for i,t in enumerate(a))%prime
   if ev(p[::2]) or ev(p[1::2]):continue
   mat=np.array([pow(y,i,prime) for i in range(d)])[:,None]*np.arange(prime)[None,:] %prime
   for j,q in enumerate(qs):
    gain=-math.log(np.prod(mf(prime,q)[mat],axis=0).mean())
    if gain>score[j]+.001 and sp.Poly.from_list(p[::-1],x).is_irreducible:
     print('FOUND',p,q,prime,y,gain,qr[j],rg[j],d*B2[j],flush=True);return 1
random.seed(114)
for d in list(range(3,30)):
 print('d',d,flush=True)
 for i in range(300):
  p=[random.choice([-1,1])]+[0]*(d-1)+[1]; idx=random.sample(range(1,d),random.randrange(1,min(6,d)))
  for a in idx:p[a]=random.choice([-1,1])
  if tryit(p):quit()
