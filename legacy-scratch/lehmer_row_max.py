from pathlib import Path
exec(open(Path(__file__).resolve().with_name('lehmer_cartesian_opt.py')).read().split('rng=Random(')[0])
from random import Random
rng=Random(361)
def score(w):
 p=prod([int(z)*2 for z in w]); v=max(abs(np.linalg.eigvals(p)))
 return log2(max(v,1))/len(w)
for l in (14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31,36,37):
 best=(-1,'')
 for i in range(6):
    w=''.join(rng.choices('01',weights=(.6,.4),k=l));r=score(w)
    for j in range(190):
        ww=list(w)
        for z in rng.sample(range(l),k=rng.choice((1,1,1,1,2,2,3,5))):ww[z]='1' if ww[z]=='0' else '0'
        ww=''.join(ww); s=score(ww)
        if s>=r or rng.random()<.008:w,r=ww,s
        best=max(best,(s,ww))
 print(l,*best,flush=True)
