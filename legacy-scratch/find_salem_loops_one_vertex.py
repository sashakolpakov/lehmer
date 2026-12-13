from math import gcd
# Lehmer polynomial and z=beta^{-1}-1; beta^-1=-beta^9-beta^8+beta^6+beta^5+beta^4+beta^3+beta^2-1
coef=[1,1,0,-1,-1,-1,-1,-1,0,1]
def mul(v):
 w=[0]+v[:-1];return [a-v[9]*b for a,b in zip(w,coef)]
pows=[[1]+[0]*9]
for _ in range(100):pows.append(mul(pows[-1]))
z=[-(coef[i+1] if i<9 else 1) for i in range(10)];z[0]-=1
base=1<<32
def encode(v):return sum(x*(base**i) for i,x in enumerate(v))
def sigs(vals):
 s={0:0}
 for j,v in enumerate(vals):s.update({k+v:m|(1<<j) for k,m in s.items()})
 return s
sigs1=[0]; enc=[encode(v) for v in pows]; cur=z.copy()
for m in range(1,44):
 cur=mul(cur); target=encode([a-b for a,b in zip(z,cur)])
 split=m//2; A=sigs(enc[:split]); B=sigs(enc[split:m]); ab=next(((i|j<<split) for s,j in B.items() if (i:=A.get(target-s)) is not None),None)
 if ab is not None:
  word=[i for i in range(m) if ab>>i&1]
  assert all(sum(pows[i][j] for i in word)==z[j]-cur[j] for j in range(10))
  print(m,word,flush=True)
