from math import gcd, log, ceil
from sympy import primerange
from itertools import product

def continued_fraction(i,p):
 a=[]
 while i:
  a.append(p//i)
  p,i=i,p%i
 return a

tested=0
for p in primerange(5,260):
 for r in range(1,p):
  m = min(b*min((r*b)%p,(-r*b)%p) for b in range(1,p))
  al=max(continued_fraction(min(r,p-r),p))
  assert m*al<=p< m*(al+2)+1
  tested+=1
print('CF precision',tested)
amount =pairs=matches=0
for n in range(2,9):
 phi=(1+5**.5)/2
 cap=ceil(2*n+4*log(n)/log(phi))
 D={(0,0)}
 for k in range(n):
  D={(b+t,a+b) for a,b in D for t in [-1,0,1]}
 D.discard((0,0))
 def canonical(pt):
  a,b=pt;g=gcd(abs(a),abs(b));g=g if (a>0 or (not a and b>0)) else -g
  return ((a//g,b//g),g)
 directions={canonical(z)[0] for z in D}
 adj={q:set() for q in directions}
 for z in D:
  zdir,_=canonical(z)
  seen=set()
  for sign in (1,-1):
   v=z
   for j in range(cap+4):
    vd,vg=canonical(v)
    if vd in directions and (sign==1 or j):
     assert vd not in seen
     seen.add(vd)
     adj[zdir].add(vd)
     assert j<=cap
     for w in D:
      wd,wg=canonical(w)
      if wd!=vd: continue
      den=gcd(vg,wg)
      assert max(abs(vg//den),abs(wg//den)) <= n*phi**((n-1)/2)+1e-6
      matches+=1
    a,b=v
    v=(b,a+b) if sign==1 else (b-a,a)
  amount+=1
 for d,neighbors in adj.items():
  for q in neighbors: assert neighbors==adj[q]
 pairs+=len(D)**2
print('nonzero native values',amount, 'pairs',pairs,'rational orbit pairs',matches)
p,y=10009,7076
n=p.bit_length()-1
R={0:()}
for i in range(n):
 v=pow(y,i,p); current=dict(R)
 for r,F in R.items():
  for s in (1,-1):
   t=(r+s*v)%p;w=F+((s,i),)
   if t not in current or len(w)<len(current[t]):current[t]=w
 R=current
for r in (5004,5005,3336,3337):
 if r in R:
  print('example',r,R[r], continued_fraction(min(r,p-r),p))
