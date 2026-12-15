"""Certify the volume estimate for the eight-dimensional neutral zonotope."""

from fractions import Fraction
from functools import cache
from itertools import permutations, product
from math import factorial, isqrt


WIDTH = 16384
SCALE = 10**6
# Rational approximants to the four roots in the open upper semicircle.
POINTS = ((-943305, 331927), (-734439, 678675),
          (456865, 889535), (-292332, 956316))


def trace_polynomial_at_cosine(a):
    """SCALE**5 times the trace polynomial at twice a/SCALE."""
    x = 2 * a
    return (x**5 + x**4 * SCALE - 5 * x**3 * SCALE**2
            - 5 * x**2 * SCALE**3 + 4 * x * SCALE**4 + 3 * SCALE**5)


def check_points():
    for a, b in POINTS:
        assert trace_polynomial_at_cosine(a) * trace_polynomial_at_cosine(a + 1) < 0
        lower, upper = sorted((a**2, (a + 1)**2))
        assert (b - 5)**2 < SCALE**2 - upper
        assert SCALE**2 - lower < (b + 5)**2
    assert all(abs(a - c) > 1 for (a, _), (c, _) in permutations(POINTS, 2))
    assert (SCALE + 6)**4 - SCALE**4 < 25 * SCALE**3


@cache
def distance_lower_numerator(exponent):
    """Lower bound for SCALE * |1 - product z_i**exponent[i]|."""
    real, imag = 1, 0
    length = sum(map(abs, exponent))
    assert 1 <= length <= 4
    for power, (a, b) in zip(exponent, POINTS):
        if power < 0:
            b = -b
        for _ in range(abs(power)):
            real, imag = real*a - imag*b, real*b + imag*a
    squared = (SCALE**length - real)**2 + imag**2
    lower = isqrt(squared) // SCALE**(length - 1) - 25
    assert lower > 0
    return lower


def gram_row_bound(degree):
    modes = [v for v in product(range(-degree, degree + 1), repeat=4)
             if sum(map(abs, v)) in range(degree, -1, -2)]
    assert len(modes) == (8 if degree == 1 else 33)
    maximum = Fraction(0)
    for u in modes:
        row = Fraction(0)
        for v in modes:
            if u != v:
                difference = tuple(a - b for a, b in zip(u, v))
                lower = distance_lower_numerator(difference)
                row += Fraction(2 * SCALE, WIDTH * lower)
        maximum = max(maximum, row)
    return maximum


def permutation_sign(p):
    inversions = sum(a > b for i, a in enumerate(p) for b in p[i + 1:])
    return (-1)**inversions


def signed_completions(p):
    """The first permutation is the identity, and the second is p."""
    def count(i, used_c, used_d):
        if i == 8:
            return 1
        a, b = i, p[i]
        if a ^ 1 == b:
            choices = [(c, c ^ 1) for c in range(8)]
        elif a == b:
            choices = [(a ^ 1, a ^ 1)]
        else:
            choices = [(a ^ 1, b ^ 1), (b ^ 1, a ^ 1)]
        total = 0
        for c, d in choices:
            if used_c & (1 << c) or used_d & (1 << d):
                continue
            inversions = ((used_c >> (c + 1)).bit_count()
                          + (used_d >> (d + 1)).bit_count())
            total += (-1)**inversions * count(i + 1, used_c | (1 << c), used_d | (1 << d))
        return total
    return permutation_sign(p) * count(0, 0, 0)


def haar_fourth_moment():
    # Relabel the four pairs, and interchange their signs independently.
    # Conjugation by such a permutation leaves the signed count invariant.
    relabelings = []
    for order in permutations(range(4)):
        for flips in product(range(2), repeat=4):
            labels = tuple(2*pair + (bit ^ flip) for pair, flip in zip(order, flips)
                           for bit in range(2))
            relabelings.append((labels, tuple(labels.index(j) for j in range(8))))
    remaining = set(permutations(range(8)))
    signed_total = 0
    while remaining:
        p = next(iter(remaining))
        orbit = {tuple(g[p[inv[i]]] for i in range(8)) for g, inv in relabelings}
        assert orbit <= remaining
        remaining.difference_update(orbit)
        signed_total += len(orbit) * signed_completions(p)
    assert signed_total == 338049
    return Fraction(factorial(8) * signed_total, 16**4)


def main():
    check_points()
    first, second = Fraction(1, 1000), Fraction(6, 1000)
    assert gram_row_bound(1) < first
    assert gram_row_bound(2) < second
    haar_fourth = haar_fourth_moment()
    empirical_second = Fraction(factorial(8), 2**8) * (1 - first**2)**4
    empirical_fourth = haar_fourth * ((1 + second)**8 - 8 * second)
    assert empirical_second**3 > Fraction(433, 100)**2 * empirical_fourth
    print("Haar determinant fourth moment:", haar_fourth)
    print("Empirical determinant first absolute moment > 433/100")


if __name__ == "__main__":
    main()
