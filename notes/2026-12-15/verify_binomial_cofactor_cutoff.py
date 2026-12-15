"""Check the fully supported degree-six census and the two sextic Gram ratios."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i + j] += u * v
    return tuple(result)


def small_cyclotomic_products():
    # Phi_n for n = 1,2,3,4,6,5,8,10,12,7,9,14,18.
    factors = [
        (-1, 1), (1, 1), (1, 1, 1), (1, 0, 1), (1, -1, 1),
        (1, 1, 1, 1, 1), (1, 0, 0, 0, 1), (1, -1, 1, -1, 1),
        (1, 0, -1, 0, 1), (1, 1, 1, 1, 1, 1, 1),
        (1, 0, 0, 1, 0, 0, 1), (1, -1, 1, -1, 1, -1, 1),
        (1, 0, 0, -1, 0, 0, 1),
    ]
    by_degree = [{(1,)}] + [set() for _ in range(6)]
    for factor in factors:
        degree = len(factor) - 1
        for n in range(7 - degree):
            by_degree[n + degree].update(multiply(p, factor) for p in by_degree[n])
    return set.union(*by_degree)


def square_roots(a):
    # (-1)^d P(X)P(-X) evaluated as a polynomial in X^2.
    d = len(a) - 1
    return [
        (-1) ** (d + j) * sum(
            (-1) ** i * a[i] * a[2 * j - i]
            for i in range(max(0, 2 * j - d), min(d, 2 * j) + 1)
        )
        for j in range(d + 1)
    ]


def passes_root_bounds(a):
    d = len(a) - 1
    b = a
    for power in (1, 2, 4, 8, 16, 32, 64, 128, 256):
        if any(abs(c) * 16**power > comb(d, i) * 25**power for i, c in enumerate(b)):
            return False
        if power < 256:
            b = square_roots(b)
    return True


def coefficients(degree):
    for sign in (1, -1):
        if degree % 2 == 0 and sign == -1:
            continue  # The middle coefficient would be zero.
        last = degree // 2
        caps = [25 * comb(degree, i) // 16 for i in range(1, last + 1)]
        for half in product(*(tuple(i for i in range(-h, h + 1) if i) for h in caps)):
            left = (sign,) + half
            reflected = left[:-1] if degree % 2 == 0 else left
            yield left + tuple(sign * x for x in reversed(reflected))


def check_census():
    cyclotomic = small_cyclotomic_products()
    expected = [(2, 2, 2), (6, 6, 4), (16, 16, 8), (216, 212, 10),
                (840, 32, 4), (51336, 26, 0)]
    for degree, row in enumerate(expected, start=1):
        candidates = matching = survivors = 0
        for a in coefficients(degree):
            candidates += 1
            ratios = Counter(Fraction(v, u) for u, v in zip(a, a[1:]) if abs(u) != abs(v))
            if max(ratios.values(), default=0) < degree - 3:
                continue
            matching += 1
            if passes_root_bounds(a):
                assert a in cyclotomic, a
                survivors += 1
        assert (candidates, matching, survivors) == row
        print(degree, *row)


def gram_determinant(coefficients, width):
    correlations = [
        sum(u * v for u, v in zip(coefficients, coefficients[i:]))
        for i in range(width)
    ]
    matrix = [[correlations[abs(i - j)] for j in range(width)] for i in range(width)]
    divisor = 1
    for k in range(width - 1):
        pivot = matrix[k][k]
        for i in range(k + 1, width):
            for j in range(k + 1, width):
                numerator = pivot * matrix[i][j] - matrix[i][k] * matrix[k][j]
                matrix[i][j], remainder = divmod(numerator, divisor)
                assert remainder == 0
        divisor = pivot
    return matrix[-1][-1]


if __name__ == "__main__":
    check_census()
    sextic = (1, -1, -1, 1, -1, -1, 1)
    host = multiply(multiply((2, 0, 1), (1, 1)), sextic)
    assert host == (2, 0, -3, 0, -2, -4, 0, 0, 0, 1)
    expected_ratio = Fraction(10936068133556871, 4083088192941926)
    for sign in (1, -1):
        a = tuple(c * sign**i for i, c in enumerate(sextic))
        assert Fraction(gram_determinant(a, 36), gram_determinant(a, 35)) == expected_ratio
    assert expected_ratio > Fraction(625, 256)
    print("Gram ratio", expected_ratio)
