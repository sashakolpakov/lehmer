import mpmath as mp
import numpy as np
import flint
import sympy as sy
from math import log,pi,sqrt
nodes={'A':('B','O'),'B':('C','D'),'C':('G','A'),'D':('E',''),'E':('F',''),'F':('A',''),'G':('H','C'),'H':('','I'),'I':('J','G'),'J':('','K'),'K':('','L'),'L':('','H'),'O':('O','')};ids=list(nodes);ea=np.eye(13)[0];D=np.zeros((2,13,13))
for i,ex in enumerate(nodes.values()):
 for j,x in enumerate(ex):
  if x:D[j,i,ids.index(x)]=1
N=D.sum(axis=0)[:-1,:-1];one=D[1,:-1,:-1];lam,V=np.linalg.eig(N); rho=lam.real.max();r=V[:,lam.real.argmax()].real;lam,W=np.linalg.eig(N.T);w=W[:,lam.real.argmax()].real;w/=w@r;P=np.outer(r,w);I=np.eye(12);T=N/rho;mean=w@one@r/rho
Pcoeff=[1,-1,-1,-1,1]
for n in (160,320,640):
 mp.mp.prec=4*n+150
 # generate a reducing prime of this exact binary width
 prime=flint.fmpz(2**n)
 while True:
  prime=flint.fmpz(sy.nextprime(int(prime)))
  roots=flint.fmpz_mod_poly_ctx(prime)(Pcoeff).roots(multiplicities=False)
  if roots: break
 p=int(prime);y=int(roots[0]);m=n-4
 A=(1+mp.sqrt(13))/2;B=1-A;be=(A+mp.sqrt(A**2-4))/2;z=(B+mp.j*mp.sqrt(4-B**2))/2
 V=mp.matrix([[be**(-i),be**i,2*mp.re(z**i),-2*mp.im(z**i)] for i in range(4)])
 G=mp.eye(4)
 for i in range(4):G[i,0]=mp.mpf(pow(y,i,p))/p
 scaled=mp.diag([1,be**(m-1),1,1])*(V**-1)*G
 grid=2**(2*n+64)
 M=flint.fmpz_mat([[int(mp.nint(scaled[j,i]*grid)) for j in range(4)] for i in range(4)])
 L,U=M.lll(transform=True)
 # Identify a lattice point near a chosen neutral wave
 h=mp.mpf('.105')*n**(-mp.mpf('.25'));target=mp.matrix([0,0,h,0]); LT=mp.matrix([[int(L[i,j]) for i in range(4)] for j in range(4)])
 k=[int(mp.nint(x)) for x in mp.lu_solve(LT,target*grid)];ell=sum(k[i]*int(U[i,0]) for i in range(4))%p
 qi=(1-y*y-y**3)%p;xi=(ell*pow(y*qi,-1,p))%p
 def centered(x):return (x+p//2)%p-p//2
 obs=[centered(ell*pow(y,j,p))/p for j in range(m)];expect=np.array([float(2*h*mp.re(z**j)) for j in range(m)]);err=max(abs(np.array(obs)-expect));assert err<.04
 wts=np.array([2*pi*(centered(xi*pow(y,j,p))/p) for j in range(n)])
 row=ea.copy();base=ea.copy();acc=0
 for wt in wts:
  row=row@(D[0]+np.exp(1j*wt)*D[1]);base=base@(D[0]+D[1]);sr=max(abs(row));sb=max(abs(base));row/=sr;base/=sb;acc+=log(sr/sb)
 actual=-acc-log(abs(row[-1])/base[-1]); zz=complex(z);s=mean*(1-mean)+2/rho**2*np.real(zz*w@one@np.linalg.solve(I-zz*(T-P),(I-P)@one@r)); predicted=2*pi**2*m*2*float(h)**2*s/abs(1-zz**2-zz**3)**2
 print('root and frequency:', y,xi);print(n,'offset',p-2**n,'phase max error %.3g'%err,'observed %.8f quadratic %.8f ratio %.8f'%(actual,predicted,actual/predicted),flush=True)
