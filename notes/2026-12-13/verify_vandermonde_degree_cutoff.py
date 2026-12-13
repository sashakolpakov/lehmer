"""Certify the determinant inequality using only integer and rational arithmetic."""

from fractions import Fraction as F
from functools import cache
from math import factorial


WEIGHTS = {
    1: 1000, 5: 53, 7: 99, 11: 152, 13: 165, 17: 174, 19: 173,
    23: 164, 29: 136, 31: 125, 37: 87, 41: 60, 43: 47, 47: 22,
}
SCALE = 10**10
TERMS = 15


def reduced_log_bounds(x):
    """Bound log(x) on [1, 2] using the positive atanh series."""
    assert 1 <= x <= 2
    z = (x - 1) / (x + 1)
    term = z
    partial = F(0)
    for i in range(TERMS):
        partial += 2 * term / (2 * i + 1)
        term *= z * z
    error = 2 * term / ((2 * TERMS + 1) * (1 - z * z))
    lower = (partial * SCALE).__floor__()
    upper = ((partial + error) * SCALE).__ceil__()
    return F(lower, SCALE), F(upper, SCALE)


LOG_TWO = reduced_log_bounds(F(2))


@cache
def log_bounds(x):
    assert x > 0
    e = x.numerator.bit_length() - x.denominator.bit_length()
    y = x / F(2)**e
    if y < 1:
        e -= 1
        y *= 2
    lo, hi = reduced_log_bounds(y)
    return lo + min(e * b for b in LOG_TWO), hi + max(e * b for b in LOG_TWO)


def floor_cuberoot(n):
    lo, hi = 0, 1 << ((n.bit_length() + 2) // 3)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**3 <= n:
            lo = mid
        else:
            hi = mid
    assert lo**3 <= n < (lo + 1)**3
    return lo


def lower_margin(d_low, d_high, h_hi, h_lo=None):
    """Certify the margin on the whole integer interval; h_lo enables the radial gain."""
    W = sum(WEIGHTS.values())
    disc = F(3108, 1000) - F(86 * 10**6, 10 * floor_cuberoot(10**18 * d_low**2))
    value = F(0)
    for p, w in WEIGHTS.items():
        hi = log_bounds(F(d_high * W, 4 * w))[1] + F(3, 2)
        radial = F(0)
        if h_lo is not None:
            lo = log_bounds(F(d_low * W, 4 * w))[0] + F(3, 2)
            x = 2 * p * h_lo
            exp_lo = sum(x**j / factorial(j) for j in range(9))
            radial = max(F(0), lo + log_bounds(1 - 1 / exp_lo)[0])
        value += 2 * WEIGHTS[1] * w * log_bounds(F(p))[0]
        value += w**2 * (disc - hi + F(2, d_high) * radial)
        value -= 2 * h_hi * p * w * (W - F(w, d_high))
    return value / sum(w**2 for w in WEIGHTS.values())


def main():
    lower, upper = log_bounds(F(23))
    h_lo, h_hi = F(23399210, 10**9), F(23399211, 10**9)
    assert h_lo < lower / 134 <= upper / 134 < h_hi
    values = [(lower_margin(d, d, h_hi, h_lo), d) for d in range(2, 278)]
    margin, degree = min(values)
    assert margin > F(35, 100000)
    print(f"Degrees 2 through 277 certified; least lower bound exceeds 0.00035 at degree {degree}.")

    start = 278
    while start < 3000:
        end = min(11 * start // 10, 2999)
        test_height = min(h_hi / 2, 556 * h_hi / start)
        assert lower_margin(start, end, test_height) > F(19, 100)
        start = end + 1
    log_3000_lo, log_3000_hi = log_bounds(F(3000))
    assert F(8) < log_3000_lo <= log_3000_hi < F(801, 100)
    assert log_bounds(F(8))[0] > F(2079, 1000)
    assert 750 * (F(2079, 1000) / F(801, 100))**3 > 556 * h_hi
    print("Under 0 < H <= ln(23)/268, degree times H exceeds 556 ln(23)/134.")


if __name__ == "__main__":
    main()
