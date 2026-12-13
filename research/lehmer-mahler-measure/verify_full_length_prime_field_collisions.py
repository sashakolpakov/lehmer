"""Exact checks for the full-length collision bound and the very-bad endpoint."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import prod

from sympy import Poly, discriminant, factor_list, symbols

T = symbols("T")


def evaluate(coefficients, point, modulus):
    value = 0
    for coefficient in reversed(coefficients):
        value = (value * point + coefficient) % modulus
    return value


def factor_distribution(length, alphabet):
    weights = Counter()
    for row in product(range(-alphabet, alphabet + 1), repeat=length):
        if not any(row):
            continue
        word = Poly.from_list(row[::-1], T)
        factors = tuple(sorted(tuple(int(c) for c in q.all_coeffs()[::-1])
                               for q, _ in factor_list(word)[1]))
        weights[factors] += prod(alphabet + 1 - abs(c) for c in row)
    assert sum(weights.values()) == (alphabet + 1) ** (2 * length) - (alphabet + 1) ** length
    return weights


def labels(weights, prime, point):
    chosen, actual = Counter(), Counter()
    for factors, weight in weights.items():
        roots = [q for q in factors if evaluate(q, point, prime) == 0]
        if roots:
            chosen[roots[0]] += weight
            for q in roots:
                actual[q] += weight
    return chosen, actual


def common_factor_budget():
    length = 4
    binary, ternary = [factor_distribution(length, k) for k in (1, 2)]
    strict = disagreements = 0
    for p in (3, 5, 7, 11, 13, 17, 19):
        for x in range(1, p):
            b, actual = labels(binary, p, x)
            t, _ = labels(ternary, p, x)
            cb, ct = b.total(), t.total()
            a = max(actual.values(), default=0)
            distinct = cb * cb - sum(w * w for w in b.values())
            assert 0 <= cb * (cb - a) <= distinct
            strict += cb > a > 0
            cross = cb * ct - sum(w * t[q] for q, w in b.items())
            if cb and ct and 2 * cross < cb * ct:
                assert any(2*w >= cb and 2*t[q] >= ct for q, w in b.items())
            disagreements += cross > 0
    assert strict and disagreements
    # Distinct characteristic-zero factors, repeated powers and a nonmonic label.
    fs = [T-1, T+1, T+2, 2*T+5, T**2+T+1]
    d = int(discriminant(prod(fs), T))
    budget = 1
    for p in (3, 5, 7, 11, 13):
        for x in range(p):
            if sum(int(f.subs(T, x)) % p == 0 for f in fs) >= 2:
                budget *= p*p
    assert abs(d) % budget == 0 and budget > 1
    return strict, disagreements


def golden_zonotope():
    columns = [(1, 0), (0, 1)]
    for _ in range(7):
        a, b = columns[-1]
        columns.append((b, a+b))
    for count in range(4, len(columns)+1):
        active = columns[:count]
        minors = sum(abs(a*d-b*c) for (a, b), (c, d) in combinations(active, 2))
        for k in (3, 5):
            points = {(0, 0)}
            for a, b in active:
                points = {(u+j*a, v+j*b) for u, v in points for j in range(-k, k+1)}
            assert len(points) >= (2*k-4)**2 * minors
    return len(columns)-3


def lehmer_root_density():
    p = T**10+T**9-T**7-T**6-T**5-T**4-T**3+T+1
    q = T**5+T**4-5*T**3-5*T**2+4*T+3
    assert Poly((T**5*q.subs(T, T+1/T)).expand()-p, T).is_zero
    assert Poly(q, T, modulus=2).is_irreducible
    factors = [T**2-2*T-1, T**3-2*T**2+2*T+2]
    assert Poly(q-prod(factors), T, modulus=5).is_zero
    assert all(Poly(f, T, modulus=5).is_irreducible for f in factors)
    assert discriminant(p, T) == 36497**2
    endpoints = [-2, Fraction(-3, 2), -1, 0, 1, 3]
    assert [bool(q.subs(T, x) > 0) for x in endpoints] == [False, True, False, True, False, True]
    assert q.subs(T, 2) < 0
    upper = Fraction(11763, 10000)
    assert p.subs(T, 1) < 0 < p.subs(T, upper)
    assert upper**10000 < 2**2351
    fixed = total = 0
    for perm in permutations(range(5)):
        for bits in product(range(2), repeat=5):
            if sum(bits) % 2 == 0:
                total += 1
                fixed += any(perm[i] == i and bits[i] == 0 for i in range(5))
    assert (fixed, total) == (756, 1920)
    return Fraction(fixed, total)


if __name__ == "__main__":
    print("Strict local excess and mixed-label disagreements:", common_factor_budget())
    print("Verified symmetric zonotopes at", golden_zonotope(), "lengths")
    print("Lehmer fixed-root density:", lehmer_root_density())
