from itertools import combinations
from math import isqrt,comb
from collections import Counter

def count(p,y,n):
 D=1<<n;x=pow(1-pow(y,n,p),-1,p); good=[(1<<D)-1]*D
 powers=[pow(y,i,p) for i in range(n)]
 A={0};g=n+1
 for j,w in enumerate(powers):
  B={(u+w)%p for u in A}
  if A&B:g=j+1;break
  A|=B
 fibers=[];adj=[0]*D
 for j in range(D):
  a=x*sum(pow(y,n-1-i,p)*(j>>i&1) for i in range(n))%p
  if j==0:fibers=[[0]*p for _ in range(n)]
  for i in range(n):
   fibers[i][a]|=1<<j
   a=(a*y+(j>>i&1))%p
 for f in fibers:
  for M in f:
   S=M
   while S:
    b=S&-S;S-=b
    adj[b.bit_length()-1]|=M^b
 allf={M for f in fibers for M in f if M};maxC=[];tri=0
 def bk(R,P,X):
  if not P and not X:maxC.append(R);return
  U=P|X;i=max((j for j in range(D) if U>>j&1),key=lambda j:(P&adj[j]).bit_count())
  choices=P & ~adj[i]
  while choices:
   b=choices&-choices;choices-=b
   j=b.bit_length()-1
   bk(R|b,P&adj[j],X&adj[j]);P^=b;X|=b
 bk(0,(1<<D)-1,0)
 witness=next((M for M in maxC if not any(M&F==M for F in allf)),0)
 if 2*n<3*g:
  assert all(M in allf for M in maxC)
  # Distinct tuple test through every possible clique cardinality, counting common-run starts by inclusion with consecutive fibers.
  bys=[set() for _ in range(max(M.bit_count() for M in maxC)+1)]
  for M in maxC:
   # Skip enumerating unusually large cliques for the auxiliary coefficient check.
   if M.bit_count()>13:return g,len(maxC),0,witness
   S=M
   while S:
    bys[S.bit_count()].add(S)
    S=(S-1)&M
  for r in range(2,len(bys)):
   pos=n*sum(comb(F.bit_count(),r) for F in fibers[0] if F.bit_count()>=r)
   neg=sum(comb((F&H).bit_count(),r) for i,f in enumerate(fibers) for F in f for H in fibers[i-1] if (F&H).bit_count()>=r)
   assert len(bys[r])==pos-neg
  return g,len(maxC),max(0,len(bys)-2),witness
 return g,len(maxC),0,witness
if __name__=='__main__':
 marks=cliques=coeff=0;sharp=[]
 for n in range(2,7):
  for p in range(3,80,2):
   if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
   for y in range(1,p):
    if pow(y,n,p)==1:continue
    g,a,b,w=count(p,y,n)
    if 2*n<3*g:
     marks+=1;cliques+=a;coeff+=b
    elif w and 2*n==3*g and len(sharp)<15:
     sharp.append((p,y,n,g,w.bit_count(),[i for i in range(1<<n) if w>>i&1]))
 print('marks maximalcliques cliqueorders',marks,cliques,coeff,'threshold witnesses',sharp)
