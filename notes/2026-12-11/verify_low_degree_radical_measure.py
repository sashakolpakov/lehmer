"""Exclude small nontorsion reciprocal irreducibles in degrees four and six."""

from itertools import product
from math import comb


def divide_monic(dividend, divisor):
    remaining = list(dividend)
    quotient = [0] * max(0, len(remaining) - len(divisor) + 1)
    for shift in reversed(range(len(quotient))):
        coefficient = remaining.pop()
        quotient[shift] = coefficient
        for i, value in enumerate(divisor[:-1]):
            remaining[i + shift] -= coefficient * value
    return quotient, remaining


def cyclotomic_polynomials(limit):
    result = {}
    for m in range(1, limit + 1):
        current = [-1] + [0] * (m - 1) + [1]
        for j, factor in result.items():
            if m % j == 0:
                current, remainder = divide_monic(current, factor)
                assert not any(remainder)
        result[m] = current
    return result


def square_roots_forward(poly):
    """Return the monic polynomial with roots equal to the squared roots."""
    degree = len(poly) - 1
    result = [0] * (degree + 1)
    for i, left in enumerate(poly):
        for j in range(i % 2, len(poly), 2):
            result[(i + j) // 2] += (-1) ** (j + degree) * left * poly[j]
    return result


def check(degree, cyclotomics):
    bounds = [13 * comb(degree, i) // 10 for i in range(1, 1 + degree // 2)]
    candidates = product(*(range(-bound, bound + 1) for bound in bounds))
    tested = 0
    for half in candidates:
        poly = [1, *half, *reversed(half[:-1]), 1]
        if any(not any(divide_monic(poly, cyclo)[1]) for cyclo in cyclotomics):
            continue
        tested += 1
        power = 1
        for _ in range(12):
            if any(abs(a) * 10**power > comb(degree, i) * 13**power
                   for i, a in enumerate(poly)):
                break
            poly = square_roots_forward(poly)
            power *= 2
        else:
            raise AssertionError((degree, half))
    return tested


if __name__ == '__main__':
    factors = list(cyclotomic_polynomials(72).values())
    for deg in (4, 6):
        count = check(deg, [f for f in factors if len(f) <= deg + 1])
        print(f'Degree {deg}: excluded {count} candidates by exact coefficient bounds.')
