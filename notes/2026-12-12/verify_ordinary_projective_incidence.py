"""Check projective lifting, the shifted-product fibers, and the boundary comparison."""

from fractions import Fraction
from itertools import combinations


def det3(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def projective_lift(pairs):
    rows = [(u, 1, -u*v, -v) for u, v in pairs]
    return tuple((-1)**j * det3([row[:j] + row[j+1:] for row in rows]) for j in range(4))


def check_lift():
    prime = 2**31-1
    endpoints = range(32)  # The actual five-site prefix at x=2.
    maps = [(u, v, s) for u in (0, 2, 8, -3) for v in (0, 4, 5) for s in (-48, 12, 24, 60)]
    total = 0
    for a, b, s in maps:
        matches = [(u, v) for u in endpoints for v in endpoints if ((u-a)*(v-b)-s) % prime == 0]
        for triple in combinations(matches, 3):
            a0, b0, c0, d0 = projective_lift(triple)
            assert c0 % prime and (a0*d0-b0*c0) % prime
            for u, v in matches:
                assert (c0*u+d0)*(c0*v-a0) == b0*c0-a0*d0 != 0
            total += 1
    assert len([(u, v) for u in endpoints for v in endpoints if u*v == 60]) == 10
    # This certifies all four-point transfers at the previously verified
    # 6144-bit root primes up to width 5900; the larger p exceeds 2^6143.
    j = 5900
    assert (24*j**4)**10 * Fraction(1177, 1000)**(4*(j-1)) < 2**6143
    return total


def projective_map(p, a, b, s):
    # The symbol p represents infinity; finite pole a maps there.
    return [p if z == a else (b+s*pow((z-a)%p, -1, p))%p for z in range(p)] + [b]


def inverse(mapping):
    result = [0] * len(mapping)
    for z, image in enumerate(mapping):
        result[image] = z
    return result


def image(mapping, points):
    return {mapping[z] for z in points}


def check_boundaries(p):
    unipotent = [(z+1)%p for z in range(p)] + [p]
    subsets = [set(values) for k in range(1, (p+1)//2+1) for values in combinations(range(p+1), k)]
    tested = 0
    for s in range(1, p):
        a, b = 2%p, 3%p
        g = projective_map(p, a, b, s)
        back = inverse(g)
        lower = [g[unipotent[back[z]]] for z in range(p+1)]
        generators = [unipotent, inverse(unipotent), lower, inverse(lower)]
        h = min(Fraction(len(set.union(*(image(t, B) for t in generators)) - B), len(B)) for B in subsets)
        assert h > 0
        for mark in range(1, p):
            prefix = {0}
            for _ in range(p.bit_length()-1):
                B = {mark*z % p for z in prefix}
                successor = B | image(unipotent, B)
                if 2*len(B) <= p+1:
                    growth = len(successor)-len(B)
                    fiber = sum((u-a)*(v-b)%p == s for u in B for v in B)
                    assert fiber == len(B & image(g, B))
                    assert 4*(growth+len(B)-fiber) >= h*len(B)
                    tested += 1
                prefix = successor
    return tested


def check_same_spectrum():
    p, x, pole = 1061, 554, 23
    assert all(p % a for a in range(2, 33))
    assert (x**10+x**9-x**7-x**6-x**5-x**4-x**3+x+1) % p == 0
    assert next(i for i in range(1, p) if pow(x, i, p) == 1) == p-1
    lane = {0}
    for i in range((p.bit_length()-1)//2):
        lane |= {(a+pow(x, 2*i, p)) % p for a in lane}
    assert len(lane) == 32 and pole not in lane
    transform = {a: -pow(a-pole, -1, p) % p for a in lane}
    def sign(a):
        t = pow(a % p, (p-1)//2, p)
        return -1 if t == p-1 else t
    for a in lane:
        for b in lane:
            assert sign(transform[a]-transform[b]) == sign(a-pole)*sign(b-pole)*sign(a-b)
    half = max(({a for a in lane if sign(a-pole) == c} for c in (1, -1)), key=len)
    def count(B):
        return len({(a+x*b)%p for a in B for b in B})
    assert (count(lane), count(transform.values()), len(half), count(half), count([transform[a] for a in half])) == (500, 684, 22, 282, 411)


if __name__ == "__main__":
    check_same_spectrum()
    print("Matched triples with exact native factorization:", check_lift())
    print("Ordinary prefix boundary cases:", sum(check_boundaries(p) for p in (5, 7, 11)))
