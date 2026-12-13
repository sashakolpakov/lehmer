from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb

def components(vertices, t):
    remaining = set(vertices)
    groups = []
    while remaining:
        frontier = [remaining.pop()]
        part = set(frontier)
        while frontier:
            v = frontier.pop()
            neighbors = {u for u in remaining if (v ^ u).bit_count() <= t}
            remaining.difference_update(neighbors)
            frontier.extend(neighbors)
            part.update(neighbors)
        groups.append(part)
    return groups

def check(weights, modulus):
    m = len(weights)
    vals = [0]
    for w in weights:
        vals += [v+w for v in vals]
    if modulus:
        vals = [v % modulus for v in vals]
    fibers = defaultdict(list)
    for i,v in enumerate(vals):
        fibers[v].append(i)
    failure = [0]*(m+1)
    for jmask in range(1<<m):
        eligible = [u for u in range(1<<m) if u & jmask == u and vals[u] == vals[jmask ^ u]]
        for t in range(1,m+1):
            parts = components(eligible,t)
            defects = sum(1 for pt in parts for u in pt if u ^ jmask not in pt)
            n = jmask.bit_count()
            tail = sum(comb(n,k) for k in range(n+1) if 2*k-n >= t)
            assert defects <= 2*tail
            failure[t] += defects * (1 << (m-n))
    for t in range(1,m+1):
        limit = 2*sum(comb(2*m,k) for k in range(m+t,2*m+1))
        assert failure[t] <= limit
        comps = [[len(pt) for pt in components(f,t)] for f in fibers.values()]
        missing = sum(sum(parts)-max(parts) for parts in comps)
        disjoint = sum(sum(parts)**2-sum(n*n for n in parts) for parts in comps)
        assert disjoint <= failure[t]
        assert missing**2 <= len(fibers)*disjoint
    return (1<<m)*m, m

tests=[([pow(x,i,p) for i in range(7)],p) for p in (3,5,7,11,13,17,19) for x in range(1,p)]
tests.extend([([1]*6+[4],127),([1,3,-2,5,6,6,-1,2],0),([2,3,5,7,11,13,17,19],0)])
sizes=[check(w,p) for w,p in tests]
print(f'{len(tests)} weight lists, {sum(n for n,_ in sizes)} mask and radius checks, {sum(n for _,n in sizes)} full component and ordinary-pair bounds.')
