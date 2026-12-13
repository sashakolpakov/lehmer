"""Exact certificates for decoding ordinary binary words at three powers.

Coefficients of integer polynomials are listed in increasing order of degree.
All comparisons, including the interval enclosures, use rational arithmetic.
Run with python3 verify_three_power_decoder.py.
"""

from fractions import Fraction as F
from itertools import product
from math import comb


LEHMER = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
TRACE = (3, 4, -5, -5, 1, 1)
THRESHOLD = (F(85464443, 10**8), F(85464444, 10**8))
LEHMER_RECIPROCAL = (F(850137, 10**6), F(850138, 10**6))


def evaluate(coefficients, x):
    value = 0
    for coefficient in reversed(coefficients):
        value = value * x + coefficient
    return value


def multiply(left, right):
    value = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            value[i + j] += a * b
    return tuple(value)


def moment(q, j):
    # The baseline sign is negative only at positions 5 through 11.
    return (q**j - 2 * q**(5 * j) + 2 * q**(12 * j)) / (1 - q**j)


def moment_interval(lo, hi, j):
    lower_numerator = lo**j - 2 * hi**(5 * j) + 2 * lo**(12 * j)
    upper_numerator = hi**j - 2 * lo**(5 * j) + 2 * hi**(12 * j)
    assert lower_numerator > 0
    return lower_numerator / (1 - lo**j), upper_numerator / (1 - hi**j)


def tail(q):
    # P(z)=z(z-q^4)(z-q^12)/denominator, hence P(1)=1.
    denominator = (1 - q**4) * (1 - q**12)
    return (moment(q, 3) - (q**4 + q**12) * moment(q, 2)
            + q**16 * moment(q, 1)) / denominator


def tail_upper(lo, hi):
    _, upper1 = moment_interval(lo, hi, 1)
    lower2, _ = moment_interval(lo, hi, 2)
    _, upper3 = moment_interval(lo, hi, 3)
    numerator = upper3 - (lo**4 + lo**12) * lower2 + hi**16 * upper1
    assert numerator > 0
    return numerator / ((1 - hi**4) * (1 - hi**12))


def verify_threshold():
    lo, hi = THRESHOLD
    assert tail(lo) < 1 < tail(hi)

    # Write the adjusted digits as sigma_4=1-a, sigma_12=1-b.
    # Put r_j=A_j-1. Cramer's rule gives a,b with the positive denominators
    # q^4(q^4-q^12), q^12(q^4-q^12), respectively.
    r1_lo, r1_hi = (value - 1 for value in moment_interval(lo, hi, 1))
    r2_lo, r2_hi = (value - 1 for value in moment_interval(lo, hi, 2))
    det_lo, det_hi = lo**4 - hi**12, hi**4 - lo**12
    assert min(r1_lo, r2_lo, det_lo) > 0
    a_lower_num, a_upper_num = r2_lo - hi**12 * r1_hi, r2_hi - lo**12 * r1_lo
    b_lower_num, b_upper_num = lo**4 * r1_lo - r2_hi, hi**4 * r1_hi - r2_lo
    assert min(a_lower_num, b_lower_num) > 0
    a_lo, a_hi = a_lower_num / (hi**4 * det_hi), a_upper_num / (lo**4 * det_lo)
    b_lo, b_hi = b_lower_num / (hi**12 * det_hi), b_upper_num / (lo**12 * det_lo)
    assert F(-143, 1000) < 1 - a_hi <= 1 - a_lo < F(-141, 1000)
    assert F(432, 1000) < 1 - b_hi <= 1 - b_lo < F(434, 1000)

    # The normalized mask vanishes at q^4,q^12. Consequently its weighted
    # sum of the three row residuals is T-1 at every q. Once the first two
    # residuals vanish, the third is denominator*(T-1), hence zero at q*.
    for q in (lo, hi):
        determinant = q**4 - q**12
        r1, r2 = moment(q, 1) - 1, moment(q, 2) - 1
        a = (r2 - q**12 * r1) / (q**4 * determinant)
        b = (q**4 * r1 - r2) / (q**12 * determinant)
        residuals = [moment(q, j) - a * q**(4*j) - b * q**(12*j) - 1
                     for j in (1, 2, 3)]
        assert residuals[:2] == [0, 0]
        assert residuals[2] == (1 - q**4) * (1 - q**12) * (tail(q) - 1)
    print("T(0.85464443) < 1 < T(0.85464444)")
    print("Throughout that interval: -0.143 < sigma_4 < -0.141,"
          " 0.432 < sigma_12 < 0.434")


def gf2_remainder(dividend, divisor):
    """Polynomial remainder in F_2[X], encoded in binary coefficients."""
    while dividend.bit_length() >= divisor.bit_length():
        dividend ^= divisor << (dividend.bit_length() - divisor.bit_length())
    return dividend


def verify_lehmer_root():
    # L(x)=x^5 R(x+1/x). The quintic R is irreducible modulo 2: any
    # reducible quintic has a linear or quadratic factor. The three monic
    # irreducibles of those degrees in F_2[X] are X, X+1, X^2+X+1.
    expanded = [0] * 11
    for i, coefficient in enumerate(TRACE):
        for j in range(i + 1):
            expanded[5 + 2*j - i] += coefficient * comb(i, j)
    assert tuple(expanded) == LEHMER
    trace_mod_two = sum((coefficient % 2) << i for i, coefficient in enumerate(TRACE))
    assert all(gf2_remainder(trace_mod_two, f) for f in (0b10, 0b11, 0b111))

    # These five disjoint sign changes account for all roots of R. The four
    # inside (-2,2) give unit-circle pairs, and the fifth gives a real
    # reciprocal pair. At any of the former real embeddings s^2-4 is
    # negative, so X^2-sX+1 is irreducible over Q(s). Thus L is minimal.
    intervals = ((-2, F(-3, 2)), (F(-3, 2), -1), (-1, 0), (0, 1), (2, 3))
    assert all(evaluate(TRACE, left) * evaluate(TRACE, right) < 0
               for left, right in intervals)
    lo, hi = LEHMER_RECIPROCAL
    assert evaluate(LEHMER, lo) > 0 > evaluate(LEHMER, hi)
    assert tail_upper(lo, hi) < F(958, 1000)
    print("Lehmer reciprocal lies in (0.850137, 0.850138);"
          " the three-power decoder margin exceeds 0.042")


def verify_first_pair_collision():
    # No two conjugates of lambda differ by a sign: otherwise the
    # irreducible L would divide L(-X), although L has mixed parity.
    # Thus the distinct squares have degree ten and minimal polynomial Q.
    reflected = tuple((-1)**i * c for i, c in enumerate(LEHMER))
    even_product = multiply(LEHMER, reflected)
    assert reflected != LEHMER and all(c == 0 for c in even_product[1::2])
    square_minimal = even_product[::2]
    assert square_minimal != LEHMER
    common_multiple = multiply(LEHMER, square_minimal)

    # Every common collision is a signed multiple of LQ. Strip any initial
    # monomial and normalize the constant coefficient to one. Through width
    # 24 its quotient has degree at most 3. The first quotient coefficients
    # are determined in sequence by the signed low coefficients of the host.
    surviving = []
    for degree in range(4):
        for digits in product((-1, 0, 1), repeat=degree):
            quotient = [1]
            for i, digit in enumerate(digits, start=1):
                known = sum(common_multiple[j] * quotient[i-j] for j in range(1, i+1))
                quotient.append(digit - known)
            if quotient[-1] == 0:
                continue
            host = multiply(common_multiple, quotient)
            if all(abs(c) <= 1 for c in host):
                surviving.append((tuple(quotient), host))
    assert len(surviving) == 1
    quotient, host = surviving[0]
    assert quotient == (1, 0, 0, 1) and len(host) == 24
    positive = [i for i, c in enumerate(host) if c == 1]
    negative = [i for i, c in enumerate(host) if c == -1]
    print("First collision at the first two powers has width 24.")
    print("One word uses sites", positive, "and the other uses", negative)


if __name__ == "__main__":
    verify_threshold()
    verify_lehmer_root()
    verify_first_pair_collision()
