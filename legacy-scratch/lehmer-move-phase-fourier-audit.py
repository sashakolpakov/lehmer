import itertools
import math
import cmath
import random
from collections import defaultdict
R=random.Random(1318)
models=tests=variance=0
def true_ideals(m,orients):
    return [v for v in itertools.product([0,1],repeat=m) if all(v[i]>=v[i+1] if d else v[i]<=v[i+1] for i,d in enumerate(orients))]
for m in range(1,10):
  for o in itertools.product([0,1],repeat=m-1):
    words=true_ideals(m,o)
    runs=[]; a=0
    while a<m-1:
      b=a+1
      while b<m-1 and o[b]==o[a]: b+=1
      runs.append([a,b]);a=b
    M=m
    for L in (2,4,8):
      ints=set()
      for a,b in runs:
        if b-a<=L: ints.update(range(a+1,b))
      exts=set()
      for j in range(m):
        rr=[(a,b) for a,b in runs if j in (a,b)]
        if j not in set.union(set(),*[set(range(a+1,b)) for a,b in runs]) and all((b-a)**2<=L for a,b in rr):
          exts.add(j)
      J=ints|exts
      for _ in range(2):
        angles=[R.uniform(-math.pi,math.pi) for __ in range(m)]
        mu=abs(sum(cmath.exp(1j*sum(a*b for a,b in zip(angles,word))) for word in words)/len(words))
        rhs=math.exp(-sum(math.sin(angles[i]/2)**2 for i in J)/(100*(L+2)))
        assert mu<=rhs+1e-12
        tests+=1
    for a,b in runs:
      groups=defaultdict(set)
      for v in words:
        groups[v[:a]+v[b+1:]].add(sum(v[a:b+1]))
      for g,T in groups.items():
        assert set(range(1,b-a+1)).issubset(T)
        variance+=1
    models+=1
print(models,tests,variance)
