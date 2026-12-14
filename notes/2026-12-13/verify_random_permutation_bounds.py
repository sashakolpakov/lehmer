"""Exact rational margins for the thirteen random permutations estimate.

Here H >= log(2)/5, g=8 theta (1-theta), r=ceil(9/g), t=pi^2/(gr),
and Theta(u)=sum_{n in Z} exp(-u n^2). Only the standard library is used.
"""

from fractions import Fraction as Q


def exp_bounds(x):
    """Enclose exp(x) for the nonnegative rationals used below."""
    terms = 64
    assert 0 <= x < terms + 2
    term = Q(1)
    total = term
    for k in range(1, terms + 1):
        term = term * x / k
        total += term
    first_omitted = term * x / (terms + 1)
    # Ratios after the first omitted term are at most x/(terms+2).
    return total, total + first_omitted / (1 - x / (terms + 2))


def arctan_bounds(x):
    """Consecutive alternating partial sums enclose arctan(x) for 0<x<1."""
    assert 0 < x < 1
    low = sum((-1)**k * x**(2*k+1) / (2*k+1) for k in range(8))
    return low, low + x**17 / 17


def pi_bounds():
    # Machin's identity: pi=16 arctan(1/5)-4 arctan(1/239).
    a, b = arctan_bounds(Q(1, 5))
    c, d = arctan_bounds(Q(1, 239))
    assert Q(333, 106) < 16*a - 4*d < 16*b - 4*c < Q(355, 113)
    return Q(333, 106), Q(355, 113)


def log_theta_upper(u):
    # n^2 >= 1+3(n-1) for positive n, and log(1+y) <= y.
    exp_lower, _ = exp_bounds(u)
    return 2 / (exp_lower * (1 - 1 / exp_lower**3))


def check_sparse():
    # Squaring the stated F(1/65) gives
    # 130^2 (2031/2015)^13 exp(-689/65).
    exp_lower, _ = exp_bounds(Q(689, 65))
    square_upper = 130**2 * Q(2031, 2015)**13 / exp_lower
    assert square_upper < Q(684, 1000)**2 < Q(69, 100)**2


def check_theta_bounds():
    pi_low, pi_high = pi_bounds()
    # Since gr >= 9, t <= pi^2/9. Keep the central term and three
    # positive pairs of the theta series at the upper bound for t.
    t_high = pi_high**2 / 9
    theta_lower = 1 + sum(2 / exp_bounds(t_high * n**2)[1] for n in (1, 2, 3))
    assert theta_lower > exp_bounds(Q(5264, 10000))[1]

    # Throughout the two theta intervals, g increases. For theta <= 1/20,
    # g <= 19/50 and r >= 24, so exp(2rH) >= 2^(48/5) > 16.
    assert 16**5 < 2**48
    assert pi_low**2 * 16 / (9 + Q(19, 50)) > 9
    assert log_theta_upper(Q(9)) < Q(25, 100000) < Q(4, 10000)

    # On the whole interval through theta=1/4, g <= 3/2 and r >= 6.
    # The lower multiplier 5.277 bounds 2^(12/5) from below.
    multiplier = Q(5277, 1000)
    assert multiplier**5 < 2**12
    assert pi_low**2 * multiplier / (9 + Q(3, 2)) > Q(49, 10)
    assert log_theta_upper(Q(49, 10)) < Q(149, 10000) < Q(15, 1000)

    # In the dense regime g=3/2 and r=6, so gr=9 exactly.
    assert pi_low**2 * multiplier / 9 > Q(578, 100)
    assert log_theta_upper(Q(578, 100)) < Q(62, 10000)
    j_lower = (Q(5264, 10000) - Q(62, 10000)) / 6
    assert exp_bounds(13*j_lower - Q(28, 1000))[0] > 3


def check_middle_endpoint(theta, b, margin):
    # Prove left - log(2e/theta) > margin by exponentiating.
    left = 104*b*(1-theta)/(9+8*theta)
    assert exp_bounds(left - 1 - margin)[0] > 2/theta


def check_middle():
    for start, end, b, left_margin, right_margin in (
        (Q(1, 65), Q(1, 20), Q(526, 1000), Q(364, 10000), Q(839, 1000)),
        (Q(1, 20), Q(1, 4), Q(51, 100), Q(6715, 10000), Q(5369, 10000)),
    ):
        # After multiplying the derivative of left-log(2e/theta)
        # by theta*(9+8theta)^2, its numerator is
        # 81+(144-1768b)*theta+64 theta^2. This numerator decreases
        # across the interval, so an interior minimum is impossible.
        assert 144 - 1768*b + 128*end < 0
        check_middle_endpoint(start, b, left_margin)
        check_middle_endpoint(end, b, right_margin)


if __name__ == "__main__":
    check_sparse()
    check_theta_bounds()
    check_middle()
    print("Sparse F < 0.684. Middle endpoint margins > 0.0364, 0.839, 0.6715, 0.5369.")
    print("Log theta numerator > 0.5264. Denominators < 0.00025 and 0.0149.")
    print("Dense 13J - log(3) > 0.028.")
