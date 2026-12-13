"""Rational certificates for first-bit separation at a mixed Lehmer product.

The degree-ten source, its real trace quintic, and their root-isolation proofs
are shared with verify_three_power_decoder.py. Only the standard library is used.
"""

from fractions import Fraction as F
from math import isqrt

from verify_three_power_decoder import LEHMER, TRACE, evaluate, verify_lehmer_root


SCALE = 10**9
RADIUS = F(851, 1000)
LAST = 80
POWER_ERROR = F(48, SCALE)

# Each row tests the prefix consisting of k ones followed by digit b.
# Coordinates use increasing real part of the four upper-half-plane nodes;
# the four real coordinates are followed by the four imaginary coordinates.
BRANCHES = (
    (1, (-1, 0), (2, 2, 1, 1, -1, 0, 1, 0)),
    (2, (-1, 0), (0, 1, 2, 1, 1, 1, 2, 1)),
    (3, (-1, 0), (2, 0, -1, 1, -1, 0, 1, 1)),
    (4, (-1, 0), (0, 1, 1, 0, 1, 1, 0, 0)),
    (5, (-1, 0), (1, 1, 2, -1, 0, 1, 0, 1)),
    (5, (1,), (1, 3, 0, 2, 2, 1, 0, 0)),
)

# Multiply this rational cofactor by H(T), the constant-one polynomial with
# the eight contracting roots. Its nonconstant coefficients are all < .97794
# in absolute value. This is the dual obstruction for a single linear test.
COFACTOR = (
    1000000, -2582010, 3067736, -1994222, 89459, 1819333, -2902755, 3048184,
    -2613490, 1482427, 326645, -1748715, 1676019, -391965, -1023407, 1359589,
    7987, -1794224, 2672740, -2912673, 2827182, -2293298, 1143235, 709321,
    -2189595, 2051582, -832368, -297463, 642262, 247908, -1389390, 1511073,
    -1182718, 805925, 487385, -2229783, 3006766, -2744803, 1552925, 371987,
    -1792190, 1906092, -1304552, 692404, -309132, 66733, 502513, -679075,
    -458654, 1692244, -1729732, 953294, -266815,
)
LINEAR_UPPER = (178691, 320763, 297146, 203399, 8070, -19035, 146187, 229989)


def bisect_root(poly, lo, hi):
    lo, hi = F(lo), F(hi)
    left_sign = evaluate(poly, lo) > 0
    assert (evaluate(poly, hi) > 0) != left_sign
    while hi - lo > F(1, 10**17):
        mid = (lo + hi) / 2
        if (evaluate(poly, mid) > 0) == left_sign:
            lo = mid
        else:
            hi = mid
    return lo, hi


def product_interval(x, y):
    products = [a * b for a in x for b in y]
    return min(products), max(products)


def scaled_floor(number):
    return number.numerator * SCALE // number.denominator


def scaled_sqrt_floor(number):
    return isqrt(number.numerator * SCALE**2 // number.denominator)


def nodes_and_powers(q):
    trace_intervals = ((-2, F(-3, 2)), (F(-3, 2), -1), (-1, 0), (0, 1))
    powers = []
    for left, right in trace_intervals:
        s = bisect_root(TRACE, left, right)
        real = tuple(v / 2 for v in product_interval(q, s))
        s_squared = product_interval(s, s)
        imag_squared = product_interval(
            (q[0]**2, q[1]**2), (1 - s_squared[1]/4, 1 - s_squared[0]/4))
        assert imag_squared[0] > 0
        a, b = scaled_floor(real[0]), scaled_sqrt_floor(imag_squared[0])
        assert scaled_floor(real[1]) <= a + 1
        assert scaled_sqrt_floor(imag_squared[1]) <= b + 1
        assert F(a*a + b*b, SCALE**2) < RADIUS**2

        # The rational complex approximation has error <4/SCALE. Rounding
        # each coordinate down after multiplication adds <2/SCALE in modulus.
        # Thus errors propagate as eps_next <= .851*eps + 6/SCALE.
        assert (1 - RADIUS) * POWER_ERROR > F(6, SCALE)
        re, im = SCALE, 0
        column = [(re, im)]
        for _ in range(LAST):
            re, im = (a*re - b*im)//SCALE, (b*re + a*im)//SCALE
            column.append((re, im))
        powers.append(column)
    return [tuple(col[i][0] for col in powers) + tuple(col[i][1] for col in powers)
            for i in range(LAST + 1)]


def filter_samples(rows, normal):
    """Return fixed-point filter values and an upper error for an entire test."""
    values = [F(sum(t*c for t, c in zip(row, normal)), SCALE) for row in rows]
    norm = sum(abs(c) for c in normal)
    error = norm * ((LAST+1)*POWER_ERROR + RADIUS**(LAST+1)/(1-RADIUS))
    return values, error


def check_branch_rejections(rows):
    for k, digits, normal in BRANCHES:
        values, error = filter_samples(rows, normal)
        tail_upper = sum(abs(v) for v in values[k+1:]) + error
        for digit in digits:
            signed_prefix = sum(values[:k]) + digit*values[k]
            assert signed_prefix - tail_upper > F(1, 100)
    print("All eleven forbidden ternary prefixes have real-linear margin > 0.01.")


def check_single_filter(q, rows):
    # L(Z)/(1-sZ+Z²) has reciprocal coefficients of degree eight, where
    # s=q+1/q. Its value at Z=T/q has constant one and the desired roots.
    s = (q[0] + 1/q[1], q[1] + 1/q[0])
    inside = [(F(1), F(1))]
    for degree in range(1, 5):
        pos = product_interval(s, inside[-1])
        prev = inside[-2] if degree >= 2 else (0, 0)
        inside.append((LEHMER[degree] + pos[0] - prev[1],
                       LEHMER[degree] + pos[1] - prev[0]))
    inside += inside[-2::-1]
    h = [product_interval(v, (1/q[1]**i, 1/q[0]**i))
         for i, v in enumerate(inside)]
    coefficient_bound = F(97794, 100000)
    for degree in range(len(COFACTOR) + len(h) - 1):
        lo, hi = F(0), F(0)
        for i, h_i in enumerate(h):
            j = degree - i
            if 0 <= j < len(COFACTOR):
                c = F(COFACTOR[j], COFACTOR[0])
                lower, upper = product_interval(h_i, (c,c))
                lo += lower
                hi += upper
        if degree == 0:
            assert lo == hi == 1
        else:
            assert -coefficient_bound < lo <= hi < coefficient_bound

    values, error = filter_samples(rows, LINEAR_UPPER)
    assert values[0] == sum(LINEAR_UPPER[:4]) > 0
    assert 1/coefficient_bound > F(10225, 10000)
    assert (sum(abs(v) for v in values[1:]) + error) / values[0] < F(10228, 10000)
    print("The optimal normalized one-filter tail lies strictly between 1.0225 and 1.0228.")


def main():
    verify_lehmer_root()
    # Trace quintic modulo 3 is X times the fifth cyclotomic polynomial.
    # That quartic is irreducible because 3 has order four modulo five.
    assert tuple(v % 3 for v in TRACE) == (0, 1, 1, 1, 1, 1)
    assert [pow(3, i, 5) for i in (1, 2, 3, 4)] == [3, 4, 2, 1]
    q = bisect_root(LEHMER, F(850137, 10**6), F(850138, 10**6))
    assert q[1] < RADIUS and q[0]**(-8) < 4
    rows = nodes_and_powers(q)
    check_branch_rejections(rows)
    check_single_filter(q, rows)


if __name__ == "__main__":
    main()
