"""Certify the finite Boyd sections using python-flint and NumPy."""

from fractions import Fraction
from itertools import product
from math import gcd

import numpy as np
from flint import arb, ctx, fmpz_mat, fmpz_poly

SCALE = 1 << 40
LOG_SCALE = 1024
MANTISSA = 4096


def certified_integer(ball):
    value = ball.unique_fmpz()
    if value is None:
        raise ArithmeticError(f"insufficient precision: {ball}")
    return int(value)


def log_table():
    log_two = arb(2).log()
    return np.array([
        0 if i == MANTISSA else certified_integer(
            (LOG_SCALE * (arb(i) / MANTISSA).log() / log_two).floor()
        )
        for i in range(MANTISSA, 2 * MANTISSA)
    ], dtype=np.int64)


def cosine_rows(n, max_frequency):
    half = (n - 1) // 2
    half_grid = np.array([2 * SCALE] + [
        certified_integer((2 * SCALE * (arb(2 * j) / n).cos_pi()).floor())
        for j in range(1, half + 1)
    ], dtype=np.int64)
    grid = np.concatenate((half_grid, half_grid[-1:0:-1]))
    indices = np.arange(half + 1)
    return [grid[(frequency * indices) % n] for frequency in range(max_frequency + 1)]


def certified_large(mark, n, cosine, logs):
    a, b, s, t = mark
    center = SCALE + s * cosine[a] + t * cosine[b] + s * t * cosine[a+b]
    magnitude = np.abs(center) - 3
    if np.any(magnitude <= 0):
        return False
    # Integers here are below 2^44, hence exact as binary64. frexp and
    # scaling by a power of two are exact. Rounding the mantissa down
    # before the interval-certified logarithm gives a lower bound.
    mantissa, exponent = np.frexp(magnitude.astype(np.float64))
    index = (mantissa * (2 * MANTISSA)).astype(np.int64) - MANTISSA
    lower = (exponent.astype(np.int64) - 1 - 40) * LOG_SCALE + logs[index]
    total = 2 * int(lower.sum()) - int(lower[0])
    degree = 2 * (a + b)
    return total > degree * LOG_SCALE + 300 * n


def survivors():
    ctx.prec = 128
    assert 49**LOG_SCALE < 40**LOG_SCALE * 2**300
    logs = log_table()
    marks = [(a, b, s, t) for a in range(1, 40)
             for b in range(a, 80 - a) if gcd(a, b) == 1
             for s, t in product((-1, 1), repeat=2)]
    assert len(marks) == 3868
    print("primitive signed sections:", len(marks), flush=True)
    stages = [(257, 3834), (1021, 3640), (4093, 929), (8191, 61), (16381, 52)]
    for n, count in stages:
        cosine = cosine_rows(n, max(a + b for a, b, _, _ in marks))
        marks = [mark for mark in marks if not certified_large(mark, n, cosine, logs)]
        assert len(marks) == count
        print(f"after grid {n}: {len(marks)} left", flush=True)
    return marks


def signed_host(a, b, s, t):
    x = fmpz_poly([0, 1])
    u, v = s * x**a, t * x**b
    return (1 + u) * (1 + u * v**2) + (1 + u + u**2) * v


def gram_determinant(f, k):
    # The upper-degree block of multiplication by X^k modulo f^2.
    d = f.degree()
    modulus = f**2
    x = fmpz_poly([0, 1])
    remainder = fmpz_poly([1])
    for bit in bin(k + d)[2:]:
        remainder = remainder**2 % modulus
        if bit == "1":
            remainder = (x * remainder) % modulus
    rows = []
    for _ in range(d):
        rows.append([remainder[j] for j in range(d, 2*d)])
        remainder = (x * remainder) % modulus
    return int(fmpz_mat(rows).det())


def check_minimum_by_remainder_vectors(f, expected):
    d = f.degree()
    k = d*d
    x = fmpz_poly([0, 1])
    power = fmpz_poly([1])
    rows = []
    for _ in range(k + d):
        rows.append([power[j] for j in range(d)])
        power = (x * power) % f
    def determinant(vectors):
        matrix = fmpz_mat(vectors)
        return int((matrix.transpose() * matrix).det())
    assert Fraction(determinant(rows), determinant(rows[:-1])) == expected


def summarize(marks):
    factors = {}
    empty = 0
    for mark in marks:
        host = signed_host(*mark)
        coefficient, decomposition = host.factor()
        assert coefficient == 1
        rest = [(f, e) for f, e in decomposition if not f.is_cyclotomic()]
        if not rest:
            empty += 1
            continue
        assert len(rest) == 1 and rest[0][1] == 1
        f = rest[0][0]
        factors[tuple(int(c) for c in f)] = f
    assert empty == 8 and len(factors) == 40
    x = fmpz_poly([0, 1])
    lehmer = x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1
    salem = x**18 - x**17 + x**16 - x**15 - x**12 + x**11 - x**10 + x**9
    salem += -x**8 + x**7 - x**6 - x**3 + x**2 - x + 1
    degree_ten = Fraction(29968795561458211947615, 20148679502331732000352)
    degree_eighteen = Fraction(
        177026737615310940484504729769169044814119421796043357066828864602516865,
        119640742711887146656047441868708241099343595414825080930777214564429589)
    target = Fraction(49, 40)**2
    assert 1 < degree_eighteen < degree_ten < target
    qualifying = []
    for f in factors.values():
        k = f.degree()**2
        ratio = Fraction(gram_determinant(f, k), gram_determinant(f, k-1))
        moduli = [abs(z) for z, e in f.complex_roots() for _ in range(e)]
        measure = arb(1)
        for radius in moduli:
            measure *= radius.max(1)
        if f in (lehmer, lehmer(-x)):
            assert ratio == degree_ten and measure < arb(118)/100
        else:
            assert measure > arb(118)/100
        if ratio <= target:
            qualifying.append(f)
            assert any(all(r > other for j, other in enumerate(moduli) if j != i)
                       for i, r in enumerate(moduli))
            if f in (salem, salem(-x)):
                assert ratio == degree_eighteen
    assert len(qualifying) == 4
    assert all(f in qualifying for f in (salem, salem(-x), lehmer, lehmer(-x)))
    check_minimum_by_remainder_vectors(salem, degree_eighteen)
    check_minimum_by_remainder_vectors(lehmer, degree_ten)
    assert signed_host(1, 10, -1, -1) == fmpz_poly.cyclotomic(12) * salem
    print("8 cyclotomic hosts; 40 distinct noncyclotomic quotients on the final list")
    print("Gram exceptions by degree: 2 in degree 10 and 2 in degree 18")
    print("minimum Gram ratio:", degree_eighteen)
    print("smallest nontrivial measure: Lehmer's number")


if __name__ == "__main__":
    summarize(survivors())
