"""Certify two subset-sum widths and the degree cutoff using integer arithmetic."""

from bisect import bisect_left
from fractions import Fraction
from math import comb, factorial, isqrt, prod


PRIME_INTERVALS = [
    (5, 0), (7, 1), (11, 2), (13, 3), (17, 4), (23, 5),
    (29, 6), (37, 7), (47, 8), (71, 9), (101, 10), (167, 11),
    (317, 12), (457, 11), (557, 10), (647, 9), (733, 8), (811, 7),
    (887, 6), (953, 5), (1033, 4), (1103, 3), (1171, 2), (1237, 1),
]


def determinant_constants():
    endpoints, weights = zip(*PRIME_INTERVALS)
    multiplicities = {1: 200}
    for p in range(2, endpoints[-1] + 1):
        if all(p % i for i in range(2, isqrt(p) + 1)):
            weight = weights[bisect_left(endpoints, p)]
            if weight:
                multiplicities[p] = weight

    T = sum(multiplicities.values())
    U = sum(j * m for j, m in multiplicities.items())
    V = sum(m * m for m in multiplicities.values())
    A = prod(j ** (2 * multiplicities[1] * m) for j, m in multiplicities.items())
    for m in multiplicities.values():
        A *= prod((2*i + 1) * (factorial(i) * comb(2*i, i))**2 for i in range(m))
    return A, T, U, V


def log_series(x):
    """Enclose log(x) for 1 <= x <= 2 by the positive atanh series."""
    assert 1 <= x <= 2
    u = Fraction(x - 1, x + 1)
    lower = sum(2 * u**j / j for j in range(1, 60, 2))
    return lower, lower + 2 * u**61 / (61 * (1 - u*u))


def log_ratio_bounds(num, den):
    """Enclose log(num/den) for num >= den by extracting a power of two."""
    assert num >= den > 0
    exponent = num.bit_length() - den.bit_length()
    if num < den << exponent:
        exponent -= 1
    scale = 1 << 80
    mantissa = (num * scale) // (den << exponent)
    lo, hi = log_series(Fraction(2))
    lower, _ = log_series(Fraction(mantissa, scale))
    _, upper = log_series(Fraction(mantissa + 1, scale))
    return exponent * lo + lower, exponent * hi + upper


def main():
    A, T, U, V = determinant_constants()
    assert (T, U, V) == (1760, 705144, 54538)
    print(f"T={T}, U={U}, V={V}")
    v = Fraction(V, 2*T*U)
    eta, epsilon = Fraction(1, 2002), Fraction(1, 10**9)

    # Machin's formula and alternating bounds for arctan(1/5) and arctan(1/239).
    pi_lower = 16*(Fraction(1, 5) - Fraction(1, 3*5**3)) - Fraction(4, 239)
    e_upper = Fraction(2719, 1000)
    assert sum(Fraction(1, factorial(i)) for i in range(9)) + Fraction(10, 9*factorial(9)) < e_upper
    log_two_lower = Fraction(693147, 10**6)
    assert log_series(Fraction(2))[0] > log_two_lower

    for b, width, improved_width, pi_factor in [
        (Fraction(317, 100), 4 * 10**24, 410 * 10**22, 500),
        (Fraction(352, 100), 44 * 10**23, 455 * 10**22, 1000),
    ]:
        power = 1 + 2*b
        assert e_upper**power.numerator < (pi_factor*pi_lower)**power.denominator
        Q = 22*b / (width*v*T)
        num, den = A * Q.numerator**V, Q.denominator**V
        bits = num.bit_length() - 1 - den.bit_length()
        assert bits > 0
        # log(N_b / width) = 1 + log(A Q^V)/V - (eta + epsilon)/v.
        margin = 1 + bits * log_two_lower / V - (eta + epsilon)/v
        assert margin > 0
        print(f"b={b}, width={width}, bit bound={bits}, log margin > {margin}")
        # At G > 22.35 the cutoff grows by G/22, and exp(margin) > 1 + margin.
        assert width * (1 + margin) * Fraction(2235, 2200) > improved_width
        print(f"Width certified at G > 22.35: {improved_width}")

    # This is the largest integer passing the same root-discriminant-22
    # certificate at H=1/2000. Monotonicity gives all intermediate degrees.
    last_degree = 10_061_914_032_501_761_895
    threshold = Fraction(T*U, 1000)
    numerator = A * 22**V
    lower, _ = log_ratio_bounds(numerator, (last_degree*T)**V)
    _, upper = log_ratio_bounds(numerator, ((last_degree + 1)*T)**V)
    assert upper < threshold < lower
    print(f"Largest certified degree at H=1/2000: {last_degree}")

    # Improve the constant 22 in the root discriminant estimate. At
    # d >= 10^12 its error term 8.6*d^(-2/3) is at most 8.6 / 10^8.
    log_rd = Fraction(31_079_999, 10**7)
    rd = Fraction(2797, 125)
    assert Fraction(3108, 1000) - Fraction(86, 10**9) > log_rd
    assert sum(log_rd**i / factorial(i) for i in range(14)) > rd
    improved_degree = last_degree * rd // 22
    assert improved_degree == 10_233_881_290_511_792_007
    print(f"Degree certified with root discriminant > {rd}: {improved_degree}")


if __name__ == "__main__":
    main()
