"""Check the range and constants in the Lehmer-versus-plastic support comparison."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-13"))
from verify_finite_binary_support_minima import plastic_lexicographic_counts

LEHMER = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
TRACE = (3, 4, -5, -5, 1, 1)
UNIT = (-2074, -3789, 1587, 4240, 1401)
UNIT_MINIMAL = (-1, 63, -1465, 14886, -55671, 1)
LOW, HIGH = F(117628, 100000), F(117629, 100000)


def evaluate(poly, x):
    total = 0
    for c in reversed(poly):
        total = total * x + c
    return total


def mod_product(a, b, monic):
    p = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            p[i + j] += x * y
    degree = len(monic) - 1
    while len(p) > degree:
        lead = p.pop()
        offset = len(p) - degree
        for i, c in enumerate(monic[:-1]):
            p[offset + i] -= lead * c
    return p + [0] * (degree - len(p))


def discriminant(poly):
    """Vandermonde square from the trace Gram matrix, with exact elimination."""
    d = len(poly) - 1
    trace = [d]
    for k in range(1, 2*d - 1):
        s = -sum(poly[-1-j] * trace[k-j] for j in range(1, min(k, d+1)))
        if k <= d:
            s -= k * poly[-1-k]
        trace.append(s)
    matrix = [[F(trace[i+j]) for j in range(d)] for i in range(d)]
    determinant = 1
    for j in range(d):
        pivot = next(i for i in range(j, d) if matrix[i][j])
        if pivot != j:
            matrix[j], matrix[pivot] = matrix[pivot], matrix[j]
            determinant *= -1
        lead = matrix[j][j]
        determinant *= lead
        for i in range(j+1, d):
            ratio = matrix[i][j] / lead
            for k in range(j+1, d):
                matrix[i][k] -= ratio * matrix[j][k]
    return determinant


def check_unit():
    assert discriminant(LEHMER) == 36497**2
    assert evaluate(LEHMER, LOW) < 0 < evaluate(LEHMER, HIGH)
    coefficient = [0] * 5
    for a in reversed(UNIT_MINIMAL):
        coefficient = mod_product(coefficient, UNIT, TRACE)
        coefficient[0] += a
    assert coefficient == [0] * 5
    assert evaluate(UNIT, 2) > 1000
    small_intervals = [(491, 492), (591, 592), (673, 674), (917, 918)]
    for a, b in small_intervals:
        assert evaluate(UNIT_MINIMAL, F(a, 10000)) * evaluate(UNIT_MINIMAL, F(b, 10000)) < 0
    assert sum(F(b, 10000)**2 for _, b in small_intervals) < 4*F(7, 100)**2


def independent_bounds(limit):
    """Count subsets inside every projective F3 hyperplane at each width."""
    hist = [Counter() for _ in range(limit+1)]
    for first in range(10):
        for rest in product(range(3), repeat=9-first):
            values = [0] * first + [1, *rest]
            for j in range(limit-10):
                values.append((-values[j]-values[j+1]+values[j+3]+values[j+4]
                               +values[j+5]+values[j+6]+values[j+7]-values[j+9]) % 3)
            occupancy = 0
            for n, value in enumerate(values, 1):
                occupancy += value == 0
                hist[n][occupancy] += 1
    result = [1]
    for n in range(1, limit+1):
        assert sum(hist[n].values()) == (3**10-1)//2
        lower = 0
        for k in range(min(n, 10)+1):
            total = comb(n, k)
            scale = 3**(10-k)
            incidence = sum(count * comb(size, k) for size, count in hist[n].items())
            excess = incidence - total * ((scale-1)//2)
            assert excess >= 0
            lower += max(0, total - excess//scale)
        result.append(lower)
    return result


def main():
    check_unit()
    support = [1] + plastic_lexicographic_counts(272)
    lower = independent_bounds(92)
    assert all(lower[n] > support[n] for n in range(4, 93))
    assert lower[92] == 4_420_845_441_176
    # Fractional writing of the neutral padding and the mean-width factor.
    assert 55671*(HIGH**10-1)*HIGH**(-123) < F(1, 1000)
    assert 55671*(1-LOW**(-10))*LOW**(-113) < F(1, 1000)
    constant = (F(1001, 1000)**2 * LOW/(LOW-1)**2 * F(16, 36497)
                * F(32, 35)**8 / (24 * F(314, 100)**4))

    def upper(n):
        return constant * (n+F(7, 10))**8 * HIGH**n

    assert all(upper(n) < support[n] for n in range(236, 273))
    lam = F(13246, 10000)
    assert upper(272) < lam**272
    assert HIGH*(1+1/(272+F(7, 10)))**8 < lam
    assert lam**3-lam-1 < 0
    print("Lehmer exceeds plastic at every width 4..92 and is below plastic at every width >=236.")
    print("The 272-digit forbidden dictionary has growth factor below 1.3246.")
    print("At width 236: plastic =", support[236], "; certified Lehmer upper bound =", int(upper(236)))


if __name__ == "__main__":
    main()
