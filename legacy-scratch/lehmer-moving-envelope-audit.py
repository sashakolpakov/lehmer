import math,itertools,collections
models=envs=resets=real=0
F=[0,1]
for i in range(2,35):F.append(F[-1]+F[-2])
phi=(1+5**.5)/2
for w in range(1,7):
 full=(1<<w)-1
 for orient in itertools.product((0,1),repeat=w-1):
  words=tuple(m for m in range(1<<w) if all(((m>>j)&1)>=((m>>(j+1))&1) if orient[j] else ((m>>j)&1)<=((m>>(j+1))&1) for j in range(w-1)))
  seen=set()
  for hints in itertools.product((-1,0,1),repeat=w):
   pm=sum((h>=0)<<j for j,h in enumerate(hints)); bits=sum((h==1)<<j for j,h in enumerate(hints))
   vals=tuple(v for v in words if v&pm==bits)
   if not vals or vals in seen: continue
   seen.add(vals);models+=1
   lo=full; hi=0
   for v in vals:lo&=v;hi|=v
   opt=hi^lo
   runs=[];i=0
   while i<w:
    if not opt&(1<<i): i+=1;continue
    start=i
    while i+1<w and opt&(2<<i):i+=1
    end=i
    while start<end:
     step=start+1
     while step<end and orient[step]==orient[start]:step+=1
     runs.append((start,step));start=step
    i+=1
   for ell in range(1,5):
    long=[(i,j) for i,j in runs if j-i>ell]
    removed=0; prod=1
    for i,j in long:
     removed|=((1<<(j+1))-(1<<i));prod*=j-i+2
    M=opt&~removed;A=M.bit_count()
    rns=[];j=0
    while j<w:
     if not M&(1<<j):j+=1; continue
     i=j
     while j<w and M&(1<<j):j+=1
     rns.append(j-i)
    assert len(vals)<=prod*math.prod(F[t+2] for t in rns)
    assert math.log(len(vals))+0.0<1e-10+math.log(prod)+min(A*math.log(2),A*math.log(phi)+(w-A+1)*math.log(2/phi))
    envs+=1
    for i in range(w):
     if not (M>>i)&1: continue
     left=max(0,i-ell); right=min(w,i+ell+1)
     obs=full^((1<<right)-(1<<left))
     possible=set(vals)
     for ext in {v&obs for v in vals}:
      assert any((v&obs)==ext and (v^(1<<i)) in possible for v in vals)
      resets+=1
for w in range(1,15):
 r=w+1;n=2*r+1+w
 for isolated in range(1+w//2):
  for dense in {0,w-2*isolated}:
   if dense<0:continue
   lo={2*i for i in range(isolated)}; more=set(range(2*isolated,2*isolated+dense)); free=lo|more
   vals=[v for v in range(1<<w) if not v&(v<<1) and all(v>>j&1==0 for j in range(w) if j not in free)]
   assert len(vals)==2**isolated*F[dense+2]
   def hist(v):
    sites=[r+j for j in range(w+1) if not ((v<<1)|v)>>j&1]+[j for j in range(w) if j not in free or v>>j&1]+[2*r+1+j for j in range(w) if v>>j&1]
    return tuple(tuple(sorted(i%t for i in sites)) for t in (r,r+1))
   assert len({hist(v) for v in vals})==1
   real+=1
print(models,envs,resets,real)
