"""Check the signature, rank and width constants with integer and rational bounds."""

from fractions import Fraction as F
from math import factorial

from verify_power_discriminant_subset_width import log_ratio_bounds


def log_bounds(x):
    return log_ratio_bounds(x.numerator, x.denominator)


def verify_signature():
    m = 200
    bits = []
    for i in range(2 * m):
        factor = (2*i + 1) * (factorial(2*i) // factorial(i))**2
        bits.append(factor.bit_length() - 1)
    exponent = sum(bits[m:]) - sum(b + 1 for b in bits[:m])
    assert (1 << exponent) > 700**(2*m*m)

    a = F(m*m, 54538)
    b_lower, b_upper = log_bounds(F(6070, 2235))
    assert F(73, 100) < a < F(735, 1000)
    assert F(999, 1000) < b_lower < b_upper < 1
    assert F(100, 73) - 1 < log_bounds(F(145, 100))[0]
    h = F(1, 2000)
    error = F(1, 10**18) + F(1, 10**20 * m*m)
    assert 2*m**4 * F(1, 10**38) < F(1, 10**20)
    assert F(700, 1) * (1-error) / (4*1760*h) > 198
    log_gain = log_bounds(F(270, 100))[1]
    assert F(999, 1000)*b_lower > log_gain
    assert F(999, 1000) - F(735, 1000)*F(145, 100)/198 > log_gain
    degree = 10_061_914_032_501_761_895
    assert degree * F(60345, 22000) > 275 * 10**17


def verify_width():
    v = F(54538, 2*1760*705144)
    eta, epsilon = F(1, 2002), F(1, 10**9)
    s = log_bounds(F(2049, 2048))[1]
    z = (eta-s)/v
    assert z > 0
    coefficient = F(762289, 100000)
    assert F(455, 100) * sum(z**j / factorial(j) for j in range(8)) > coefficient
    gain = F(270, 100)
    width = F(216, 10)
    # e < 11/4 by summing its series and bounding the tail geometrically.
    assert sum(F(1, factorial(i)) for i in range(5)) + F(1, 100) < F(11, 4)
    assert 4*(coefficient*gain)**2 > F(11, 4)*width**2
    h = F(47718, 10**8)
    assert s + epsilon - v/2 < h
    assert F(352, 100)/(s+epsilon) > 7200

    r = 250
    # An alternating Taylor lower bound for e^(-x) at x=4rh < 1.
    x = 4*r*h
    assert 0 < x < 1
    ratio = sum((-x)**j / factorial(j) for j in range(8))
    # Floor each term before calling the logarithm routine.
    scale = 10**12
    total = sum((ratio**j * scale) // 1 for j in range(14))
    radial = min(F(1), log_bounds(F(total, scale))[0])
    pi_lower = 16*(F(1, 5)-F(1, 3*5**3)) - F(4, 239)
    b = log_bounds(r*pi_lower)[0]/2 - r*h + radial/2
    assert b > F(3697, 1000)
    assert coefficient*gain*F(3697, 3520) > width
    assert 2*r*h+1 < log_bounds(F(r, 60))[0]
    print('Effective root discriminant > 60.345; degree cutoff > 2.75e19.')
    print('Binary width at 2049/2048 > 2.16e25; radial rank coefficient > 3.697.')


if __name__ == '__main__':
    verify_signature()
    verify_width()
