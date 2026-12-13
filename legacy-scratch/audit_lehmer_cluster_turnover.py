from itertools import product
from sympy import primerange

def circ(z,p):
 return min(z%p,(-z)%p)
def clusters(A,p,n):
 comps=[]
 for x in set(A):
  if not any(x in c for c in comps):
   comps.append({z for z in A if circ(x-z,p)<=n})
 assert len(set.union(*comps))==sum(map(len,comps))
 def arc(c):
  x=next(iter(c))
  shift=[(z-x+p//2)%p-p//2 for z in c]
  a,b=min(shift),max(shift)
  assert b-a<=n
  return (2*x+a+b)%(2*p),b-a+1
 return [arc(c) for c in comps],{x:j for j,c in enumerate(comps) for x in c}
cases=0;tests=0
for p in primerange(7,180):
 n=p.bit_length()-1
 if p<=4*n: continue
 for y in range(1,p):
  vals=[pow(y,i,p) for i in range(n)]
  words=[0]
  for t in vals: words+=[(t+a)%p for a in words]
  S=set(words)
  T=min((v for a in S for b in S if (v:=circ(a-b,p))>n),default=p)
  if T<=2*n:continue
  for mask in range(1<<n):
   a={words[u] for u in range(1<<n) if not(u&~mask)}
   arcs,cls=clusters(a,p,n);m=len(arcs);tally=sum(v for _,v in arcs)
   costs=[]
   for j,t in enumerate(vals):
    if (1<<j)&mask:continue
    new=a|{(x+t)%p for x in a}; newarcs,newcls=clusters(new,p,n)
    b=len(newarcs)-m;s=sum(v for _,v in newarcs)-tally-b
    assert min(s,b)>=0
    sources={newcls[x]:cls[x] for x in a}
    edges={ (cls[x],sources[newcls[(x+t)%p]]) for x in a if newcls[(x+t)%p] in sources }
    assert m-len(edges)==b
    drift2=sum(circ(arcs[c][0]+2*t-arcs[d][0],2*p) for c,d in edges)
    assert drift2<=2*s
    costs.append((t,b,s))
   for hs in product(range(-2,3),repeat=min(3,len(costs))):
    B=sum(abs(h)*b for h,(t,b,s) in zip(hs,costs))
    if B>=m:continue
    D=circ(sum(h*t for h,(t,b,s) in zip(hs,costs)),p)
    enumer=min(n*sum(map(abs,hs))*(m-B),sum(abs(h)*s for h,(t,b,s) in zip(hs,costs)))
    assert min(D,T-D)*(m-B)<=enumer
    tests+=1
   cases+=1
print(cases,tests)
