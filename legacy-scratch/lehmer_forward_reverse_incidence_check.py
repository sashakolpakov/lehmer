from collections import Counter
from math import comb

p, y = 1033, 655
n = p.bit_length() - 1
assert (y**10 + y**9 - y**7 - y**6 - y**5 - y**4 - y**3 + y + 1) % p == 0
powers = [(pow(y, i, p), pow(y, -i, p)) for i in range(n)]

def cloud(steps):
    points = {(0, 0)}
    for a, b in steps:
        points |= {((x + a) % p, (z + b) % p) for x, z in points}
    return points

def folded(m):
    sums = {0}
    for i in range(-m, m + 1):
        term = pow(y, i, p) + pow(y, -i, p)
        sums |= {(x + term) % p for x in sums}
    return sums

points = cloud(powers)
num_lines = {}
rich = Counter()
for s in [None, *range(p)]:
    fibres = Counter(x if s is None else (z - s*x) % p for x, z in points)
    num_lines[s] = len(fibres)
    rich.update(v for v in fibres.values() if v >= 2)
print("forward, reverse, joint:", len(set(x for x, _ in points)),
      len(set(z for _, z in points)), len(points))
v = min(num_lines.values())
print("min projected size and all attaining slopes:", v, [s for s, k in num_lines.items() if k == v])
print("line cardinalities ≥2 and their frequencies:", sorted(rich.items()))
print("pairs and triples:", sum(comb(k, 2)*v for k, v in rich.items()),
      sum(comb(k, 3)*v for k, v in rich.items()))
assert sum(comb(k, 2)*v for k, v in rich.items()) == comb(len(points), 2)
m = (n-1)//2
for r in range(m+1):
    L = 2*(m-r)+1
    a = cloud(powers[:L]); b = folded(m)
    fold_sizes = []
    for j in range(m-r,m+r+1):
        proj = {(pow(y,r-j,p)*x+pow(y,j-r,p)*z)%p for x,z in a}
        assert proj <= b
        fold_sizes.append(len(proj))
    print("r, L, translated folded projections, full fold:", r, L, fold_sizes,len(b))
