from collections import defaultdict
from itertools import product,combinations
from math import comb,log
F=[0,1]
for j in range(30): F.append(sum(F[-2:]))
def antichain_check(words,w):
    # complement odd sites and remove fixed coordinates.
    odd=sum(1<<j for j in range(1,w,2))
    z={v^odd for v in words}
    always=(1<<w)-1
    ever=0
    for b in z: always&=b;ever|=b
    active=ever^always
    # read implication relation from common supports. On active sites x implies y iff every z containing x contains y.
    pred={}
    for i in range(w):
        if not active>>i&1:continue
        q=active
        for v in z:
            if v>>i&1:q&=v
        pred[i]=q^1<<i
    zz={v^always for v in z}
    ideals={v for v in range(1<<w) if v&active==v and all(not(v>>i&1) or (v&d)==d for i,d in pred.items())}
    assert ideals==zz
    aa=[v for v in ideals|set(range(1<<w)) if (v&active)==v and all(not(v>>i&1) or not(v&d) for i,d in pred.items())]
    assert len(aa)==len(words)
    chosen=max(aa,key=int.bit_count)
    a=chosen.bit_count()
    base=always
    for i,d in pred.items():
        if chosen>>i&1:base|=d
    sub=chosen
    while 1:
        assert (base|sub) in z
        if not sub: break
        sub=(sub-1)&chosen
    return a
def check_profiles(r,w):
    n=2*r+w+1
    # Packed joint histogram; bit-length enough for differences. Use iterative dictionary DP holding masks of high bits for each e.
    pos=[(1<<(3*(i%r)))+(1<<(3*(r+i%(r+1)))) for i in range(n)]
    sums=[0]
    for j,d in enumerate(pos): sums += [a+d for a in sums]
    table=defaultdict(lambda:[set(),set()])
    for b,s in enumerate(sums): table[s][b>>(2*r)&1].add(b>>(2*r+1))
    mx=max(sum(map(len,o)) for o in table.values())
    assert mx==F[w+2]+1,(r,w,mx)
    classes=set()
    for group in table.values():
        for co in group:
            if co:classes.add(tuple(sorted(co)))
    for z in classes: antichain_check(z,w)
    return len(sums),len(table),sum(bool(co) for rec in table.values() for co in rec),len(classes)
stats=[0]*4
for r in range(2,7):
    for w in range(1,r):
        ret=check_profiles(r,w)
        stats=[a+b for a,b in zip(stats,ret)]
print('words,histograms,phases,distinct phase models (per width):',stats)
count=0
for p in [3,5,7,11,13,17,19,23,29,31,37,41,43]:
 for y in range(1,p):
  for w in range(1,9):
   vals=[1]
   for j in range(w-1):vals.append(vals[-1]*y%p)
   E=[0]
   for v in vals:E += [(e+v)%p for e in E]
   S=len(set(E))
   for A in range(1,1<<w):
    k=A;z={0}
    while k:z.add(E[k]);k=(k-1)&A
    assert len(z)**(2*w-1)>=S**A.bit_count()
    count+=1
print('original widths, multipliers and masks for Shearer:',count)
