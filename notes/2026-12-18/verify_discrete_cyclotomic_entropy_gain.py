"""Certify the additional finite and tail savings in the cyclotomic entropy proof."""

from collections import Counter
from fractions import Fraction as F
from math import isqrt


def exp_bounds(x):
    """Positive Taylor sum and a geometric majorant of its remainder."""
    assert 0 <= x < 21
    term = F(1)
    total = term
    for j in range(1, 21):
        term *= x / j
        total += term
    return total, total + term * x / 21 / (1 - x / 22)


def check_gibbs_endpoint(t, s):
    low_t, _ = exp_bounds(t)
    low_3t, _ = exp_bounds(3 * t)
    theta_upper = 1 + 2 / (low_t * (1 - 1 / low_3t))
    _, rhs_exp = exp_bounds(t * s / 2 + 1 / (3 * (1 + s)))
    pi_lower = F(333, 106)
    e_lower, _ = exp_bounds(F(1))
    assert pi_lower * e_lower * (1 + 3 * s) / 6 > theta_upper**2 * rhs_exp


def log_bounds(x):
    """Enclose log(x) by the atanh expansion, used only for x in [1,2]."""
    a = (x - 1) / (x + 1)
    assert 0 <= a <= F(1, 3)
    lo = 2 * sum(a ** (2 * j + 1) / (2 * j + 1) for j in range(8))
    return lo, lo + 2 * a**17 / (17 * (1 - a*a))


def prime_corrections():
    rank_fraction = F(1)
    gram_product = F(1)
    harmonic = F(0)
    savings = F(0)
    variance = F(0)
    log_sum_lo = F(0)
    log_square_sum_hi = F(0)
    for q in range(2, 318):
        harmonic += F(1, q - 1)
        lo, hi = log_bounds(F(q, q - 1))
        log_sum_lo += lo
        log_square_sum_hi += hi * hi
        if any(q % j == 0 for j in range(2, isqrt(q) + 1)):
            continue
        if q >= 7:
            savings += rank_fraction / (6 * (q + gram_product))
        variance += log_square_sum_hi / (q - 1) - (log_sum_lo / (q - 1)) ** 2
        gram_product *= 1 + harmonic / (q - 1)
        rank_fraction *= F(q - 1, q)
    assert savings > F(162, 10000)
    assert rank_fraction > F(96, 1000)
    assert variance < F(61, 100)
    assert 1 + variance < F(127, 100) ** 2
    tail_saving = rank_fraction * (F(1, 2) - F(127, 800)) / 6
    assert tail_saving > F(54, 10000)


def odd_starting_collision():
    counts = Counter({(0, 0): 1})
    for a, b in ((1, 0), (0, 1), (-1, -1)):
        shifted = {(x + a, y + b): ways for (x, y), ways in counts.items()}
        counts.update(shifted)
    differences = Counter()
    for (a, b), first in counts.items():
        for (x, y), second in counts.items():
            differences[(a - x, b - y)] += first * second
    numerator = sum(v**5 for v in differences.values())
    assert numerator == 146854
    # Entropy/site > .5931 is equivalent to exp(15*.5931) < 2^30/numerator.
    _, hi = exp_bounds(F(5931, 10000))
    assert hi**15 * numerator < 2**30
    _, log_two_upper = log_bounds(F(2))
    assert F(5931, 10000) - 2 * F(206, 1000) + F(4, 15) * (1 - log_two_upper) > F(262, 1000)


if __name__ == "__main__":
    for t, lo, hi in (
        (F(6), F(0), F(1, 10)),
        (F(7, 2), F(1, 10), F(3, 5)),
        (F(9, 4), F(3, 5), F(1)),
    ):
        for endpoint in (lo, hi):
            check_gibbs_endpoint(t, endpoint)
    prime_corrections()
    odd_starting_collision()
    assert exp_bounds(F(2265, 10000))[0] > F(5, 4)
    print("Verified Gibbs endpoints, prime-adjunction savings, and odd-cycle collision bound.")
