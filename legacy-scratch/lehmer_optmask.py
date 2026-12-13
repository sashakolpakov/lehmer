from pathlib import Path
exec(open(Path(__file__).resolve().with_name('lehmer_shiftmask_search.py')).read().split('for sz in (1,2,3')[0])
from random import Random
rng=Random(359)
def score(w):return rate([int(c) for c in w])
for sz in (10,11,12,13,14,15,16,17,18,19,20,22,23,24,25,29):
    w=''.join(rng.choices('01',weights=[.8,.2],k=sz));r=score(w); best=(r,w)
    for i in range(100):
        a=list(w)
        for j in rng.sample(range(sz),k=rng.choice([1,1,1,2,3,4])):a[j]='01'[a[j]=='0']
        a=''.join(a);s=score(a)
        if s>=r or rng.random()<.05:
            w,r=a,s
        best=max(best,(s,a))
    print(sz,*best,flush=True)
