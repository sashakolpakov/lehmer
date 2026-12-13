import numpy as np, sympy as s
from scipy.optimize import linprog
from math import comb
x=s.symbols('x')
def rec(t,d):
    if len(t)<d:
        for c in (t[-1]-1,t[-1],t[-1]+1):
            if abs(c)<=4:yield from rec(t+[c],d)
    else:
        for sig in [1,-1]:
            c=sig-2*sum(t)
            if abs(c-t[-1])<=1:yield t+[c]+t[::-1]
bests=1000;cnt=0
for d in range(3,14):
    for q in rec([1],d):
        if max(map(abs,q))<2: continue
        for sgn in (-1,1):
            p=[c*sgn**i for i,c in enumerate(q)]
            rr=np.roots(p)
            ext=[z for z in rr if abs(z)>1.0001];ins=[z for z in rr if abs(z)<.9999]
            if len(ext)!=1 or len(ins)!=1 or abs(ext[0].imag)>1e-7 or not 1<ext[0].real<2:continue
            target=sgn; n=len(p)+1
            z=[z for z in rr if abs(abs(z)-1)<1.e-7 and z.imag>0]
            if len(z)!=d-1:continue
            # Annihilation by all neutral conjugates iff the real polynomial
            # is a cubic multiple of their monic degree-(2d-2) polynomial.
            pp=np.poly([z for z in rr if abs(abs(z)-1)<.00001]).real
            mat=np.zeros((n,4))
            for j in range(4):mat[j:j+len(pp),j]=pp
            rhs=np.array([target**j for j in range(n)])@mat
            opt=linprog(-rhs,A_ub=np.vstack([mat,-mat]),b_ub=np.ones(2*n),bounds=[(None,None)]*4,method='highs')
            if not opt.success or -opt.fun>min(1.0,bests): continue
            f=s.Poly.from_list(p,x)
            if not f.is_irreducible:continue
            bests=-opt.fun;cnt+=1
            print('degree',2*d,'n',n,'target',target,'rho',round(ext[0].real,8),'lp',bests,'coeffs',p,flush=True)
            # proxy divided differences
            ds=sorted(abs(target-z) for z in rr if abs(abs(z)-1)<1e-6)
            ddb=min(comb(n,k+1)*np.prod(ds[:k]) for k in range(len(ds)+1));print('binned',ddb,flush=True)
            if bests<.8:quit()
    print('through',2*d,flush=True)
