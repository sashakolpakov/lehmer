"""Certify the exponent estimate in sampling-close-pairs-in-a-heavy-subset-sum-fiber.md."""

from fractions import Fraction as Q
from functools import cache


def log_series(y):
    """Bounds for the natural log on [1, 2] from 12 terms of the atanh series."""
    assert 1 <= y <= 2
    z = (y - 1) / (y + 1)
    partial = sum(2 * z**j / j for j in range(1, 24, 2))
    remainder = 2 * z**25 / (25 * (1 - z*z))
    return partial, partial + remainder


LN2_LO, LN2_HI = log_series(Q(2))


def log_bits(x):
    """Bounds for the binary log of a rational at least one."""
    assert x >= 1
    shift = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 2**shift:
        shift -= 1
    lo, hi = log_series(x / 2**shift)
    return shift + lo / LN2_HI, shift + hi / LN2_LO


@cache
def entropy(x):
    assert 0 <= x <= 1
    if x == 0 or x == 1:
        return Q(0), Q(0)
    y = 1 - x
    l1, h1 = log_bits(1 / x)
    l2, h2 = log_bits(1 / y)
    return x*l1 + y*l2, x*h1 + y*h2


def clamp(x, lo, hi):
    return max(lo, min(hi, x))


def certify():
    assert entropy(Q(1, 10))[1] + Q(1, 10) < Q(57, 100)
    assert entropy(Q(18, 100))[1] < Q(7, 10)
    worst = Q(0)
    for j in range(100, 510):
        lo, hi = Q(j, 1000), Q(j + 1, 1000)
        # H(u)-u peaks at 1/3. The positive slack dominates rounding the two blocks.
        peak = clamp(Q(1, 3), lo, hi)
        threshold = entropy(peak)[1] - peak + Q(1, 2000)
        q = next(Q(k, 1000) for k in range(1, 500)
                 if entropy(Q(k, 1000))[0] > threshold)
        assert q < min(lo, 1 - hi)
        v = 2*q*(1 - q)
        # H is concave. Use its maximum on the first interval, minimum on the last.
        first = entropy(clamp(Q(1, 2), lo, hi))[1]
        last = min(entropy((u - v/2) / (1 - v))[0] for u in (lo, hi))
        upper = 2*first - lo - v/2 - (1 - v)*last
        worst = max(worst, upper)
    assert worst < Q(748, 1000)
    print("410 rational intervals certify a uniform exponent below 0.748.")
    print(f"Largest certified upper endpoint, rounded for display: {float(worst):.9f}")


if __name__ == "__main__":
    certify()
