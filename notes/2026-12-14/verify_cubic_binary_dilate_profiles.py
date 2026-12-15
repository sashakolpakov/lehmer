"""Exact checks for the four cubic binary subset-sum profiles."""

from collections import defaultdict
from fractions import Fraction
from functools import reduce
from itertools import product
from math import gcd


# P = X^3 + A*X^2 + B*X - 1. Entries use ascending powers of z.
PROFILES = {
    (0, -1): (
        [1,-1,0,1,0,0,-1,1,1,-2,1,0,0,0,-1,2,-1,-1,1,0,1,-2,0,2,0,0,-2,2,2,0,-2,0,4,2,-2,-2],
        [1,-3,2,1,0,-2,1,0,0,-2,6,-4,-2,-1,6,-1,-3,-2,5,-2,1,-3,4,-3,1,-1,2,-1],
        (179, 444),
    ),
    (-1, 0): (
        [1,-1,1,0,0,-1,2,-2,2],
        [1,-3,3,-2,2,-3,6,-7,7,-7,4,-2,1],
        (49, 77),
    ),
    (-2, 1): (
        [1,-1,-1,2,0,-2,2],
        [1,-3,1,4,-4,0,4,-5,3,-1],
        (13, 21),
    ),
    (-1, -1): ([1], [1,-2,0,0,1], (7, 5)),
}


def trimmed(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def divrem(poly, divisor):
    remainder = list(map(Fraction, poly))
    quotient = [Fraction(0)] * max(0, len(poly) - len(divisor) + 1)
    while len(remainder) >= len(divisor):
        offset = len(remainder) - len(divisor)
        top = remainder[-1] / divisor[-1]
        quotient[offset] = top
        for index, value in enumerate(divisor, offset):
            remainder[index] -= top * value
        trimmed(remainder)
    return trimmed(quotient), remainder


def value(poly, x):
    result = 0
    for coefficient in reversed(poly):
        result = result*x + coefficient
    return result


def derivative(poly):
    return [i*c for i, c in enumerate(poly) if i]


def variations(chain, x):
    signs = [value(poly, x) for poly in chain]
    signs = [q > 0 for q in signs if q]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def check_cubic_census():
    # After negation or inversion a nonreal cubic has a positive real root >1.
    normalized = set()
    for A, B, C in product(range(-5, 6), range(-5, 6), (-1, 1)):
        poly = [C, B, A, 1]
        if not value(poly, 1) or not value(poly, -1):
            continue
        chain = [poly, derivative(poly)]
        while True:
            _, rem = divrem(chain[-2], chain[-1])
            if not rem:
                break
            chain.append([-v for v in rem])
        def roots(left, right):
            return variations(chain, left) - variations(chain, right)
        if roots(-20, 20) == 3:
            assert roots(-2, Fraction(-1, 2)) + roots(Fraction(1, 2), 2) < 3
        elif roots(1, 2):
            assert C == -1
            normalized.add((A, B))
    assert normalized == set(PROFILES)


def endpoint_counts(A, B, numerator, denominator, sizes):
    zero = (0, 0, 0)
    def multiply_and_add(carry, digit):
        r, s, t = carry
        return (t+digit, r-B*t, s-A*t)

    # No difference on a path from zero back to zero can leave this box.
    parents = defaultdict(list)
    visited = {zero}
    pending = [zero]
    while pending:
        carry = pending.pop()
        for digit in (-1, 0, 1):
            out = multiply_and_add(carry, digit)
            if max(map(abs, out)) <= 100:
                parents[out].append(carry)
                if out not in visited:
                    visited.add(out)
                    pending.append(out)
    productive = {zero}
    pending = [zero]
    while pending:
        for carry in parents[pending.pop()]:
            if carry not in productive:
                productive.add(carry)
                pending.append(carry)
    # A frontier consists of the carries from strictly smaller competing words.
    # Reading a one introduces a new competitor with a zero at the same place.
    # A zero carry reached by such a competitor permanently defeats this prefix.
    frontiers = [frozenset()]
    index = {frontiers[0]: 0}
    transitions = []
    for frontier in frontiers:
        row = []
        for actual in (0, 1):
            following = None
            if frontier is not None:
                next_set = {
                    multiply_and_add(carry, actual-other)
                    for carry in frontier for other in (0, 1)
                } & productive
                if actual:
                    next_set.add((1, 0, 0))
                if zero not in next_set:
                    following = frozenset(next_set)
            if following not in index:
                index[following] = len(frontiers)
                frontiers.append(following)
            row.append(index[following])
        transitions.append(row)
    assert (len(productive), len(frontiers)) == sizes
    assert (1, 0, 0) in productive
    # det(I-zT) has degree <= N, the adjugate degree <= N-1.
    limit = max(len(frontiers) + max(len(numerator), len(denominator)), 64)
    completions = [int(frontier is not None) for frontier in frontiers]
    counts = []
    for _ in range(limit):
        n = len(counts)
        counts.append(completions[0])
        convolution = sum(q*counts[n-i] for i,q in enumerate(denominator[:n+1]))
        assert convolution == (numerator[n] if n < len(numerator) else 0)
        completions = [completions[u]+completions[v] for u,v in transitions]
    return counts


def product_poly(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def check_plastic_asymptotic():
    numerator, denominator, _ = PROFILES[0, -1]
    h = [1,-1,0,1,-1,0,1,-1,0,-1,1,0,-1,0,0,0,0,-1,1,-1]
    factors = [[1, -1]]*3 + [[1, 1, 1], [1, 0, -1, -1], h]
    assert reduce(product_poly, factors) == denominator
    # Schur recursion on the reciprocal of h evaluated at (6/5)*X.
    poly = [v*6**i*5**(19-i) for i, v in enumerate(reversed(h))]
    while len(poly) > 1:
        assert abs(poly[0]) < abs(poly[-1])
        poly = [poly[-1]*poly[i]-poly[0]*poly[-1-i] for i in range(1,len(poly))]
        g = reduce(gcd, poly)
        poly = [v//g for v in poly]
    # Verify -rho*N(1/rho)/Q'(1/rho)=(7323+12032*rho+9106*rho^2)/1725.
    p = [-1, -1, 0, 1]
    common_degree = max(len(numerator)-1, len(denominator)-2)
    def reversed_to_common(poly):
        return [0]*(common_degree+1-len(poly)) + list(reversed(poly))
    a = product_poly([0,1725], reversed_to_common(numerator))
    b = product_poly([7323,12032,9106], reversed_to_common(derivative(denominator)))
    a += [0]*(len(b)-len(a)); b += [0]*(len(a)-len(b))
    assert not divrem(trimmed([u+v for u,v in zip(a,b)]), p)[1]


def main():
    check_cubic_census()
    counts = [endpoint_counts(A,B,*profile) for (A,B),profile in PROFILES.items()]
    fibonacci = [0, 1]
    while len(fibonacci) < 68:
        fibonacci.append(sum(fibonacci[-2:]))
    for n in range(64):
        golden = fibonacci[n+3]-1
        assert min(golden, 2**n, *(seq[n] for seq in counts)) == (
            golden if 3 <= n <= 8 else counts[0][n]
        )
    assert 87**64 > 200*80**64
    check_plastic_asymptotic()
    print("Cubic census, four exact generating functions, and finite-width minima passed.")


if __name__ == "__main__":
    main()
