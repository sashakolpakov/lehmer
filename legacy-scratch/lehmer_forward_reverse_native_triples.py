from collections import Counter
from math import comb


# Pocklington chain. At each step the known prime factor exceeds sqrt(v).
from math import gcd, isqrt
q0 = 4990980259
assert all(q0 % k for k in range(2, isqrt(q0)+1))
for v in (261846788308177, 206490320191459433161489,
          1041764314397931986243028153901):
    assert (v-1) % q0 == 0 and q0*q0 > v
    assert pow(2,v-1,v) == 1 and gcd(pow(2,(v-1)//q0,v)-1,v) == 1
    q0 = v
assert 200**10 * 2**18 < q0

def run(p,y,n):
 steps = [(pow(y,i,p),pow(y,-i,p)) for i in range(n)]
 cloud=[(0,0)]
 for a,b in steps: cloud += [((x+a)%p,(z+b)%p) for x,z in cloud]
 assert len(set(cloud))==len(cloud)
 inv = {dx:pow(dx,-1,p) for x,_ in cloud for u,_ in cloud if (dx:=(u-x)%p)}
 centers = 0
 directions = set()
 max_len=0
 for x,z in cloud:
  bunch = Counter((v-z)*inv[(u-x)%p]%p if x!=u else None for u,v in cloud if (u,v)!=(x,z))
  directions.update(bunch)
  centers +=sum(comb(m,2) for m in bunch.values())
  max_len=max(max_len,1+max(bunch.values()))
 assert centers % 3 == 0
 print(p,y,n,len(cloud),len(directions),centers//3,max_len)
for y in [2,1004]:
 p=y**10+y**9-y**7-y**6-y**5-y**4-y**3+y+1
 run(p,y,10)
