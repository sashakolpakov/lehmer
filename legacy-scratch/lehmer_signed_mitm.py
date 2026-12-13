import itertools,sys
a,h,w=map(int,sys.argv[1:]); p=[1,1,0,-1,-1,-1,-1,-1,0,1,1]
v=[1]+[0]*9;rems=[]
for i in range(a*w+1):
 if i%a==0 and (i//a)%5 in (0,h):rems.append((i//a,v[:]))
 v=[(v[j-1] if j else 0)-v[-1]*p[j] for j in range(10)]
bound=2*(max(sum(abs(v[j]) for _,v in rems) for j in range(10)))+1
iv=[(i,sum(c*bound**j for j,c in enumerate(v))) for i,v in rems]
def words(v):
 out=[0]
 for i,a in v:out=[x+y for y in (0,a,-a) for x in out]
 return out
def decode(n,ls):
 out=[]
 for i,v in ls:
  n,j=divmod(n,3)
  if j:out.append((i,[0,1,-1][j]))
 return out
target=-iv[0][1];lc=(len(iv)-1)//2
aa,bb=iv[1:1+lc],iv[1+lc:]
left={v:i for i,v in enumerate(words(aa))}
best=w+1; witness=None
for i,v in enumerate(words(bb)):
 j=left.get(target-v)
 if j is None: continue
 sol=[(0,1)]+decode(j,aa)+decode(i,bb)
 if sol[-1][0]<best:best=sol[-1][0]; witness=sol
print(a,h,w,best if witness else 'none',witness)
