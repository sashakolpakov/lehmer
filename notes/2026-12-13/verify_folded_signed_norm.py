"""Certify the folded norm bound at width 556 and every degree at least 278."""

from fractions import Fraction as F


def exp_bounds(x, degree=36):
    """Use the positive Taylor series and a geometric bound on its tail."""
    assert 0 <= x < degree + 2
    term = F(1)
    partial = term
    for n in range(1, degree + 1):
        term *= x / n
        partial += term
    next_term = term * x / (degree + 1)
    return partial, partial + next_term / (1 - x / (degree + 2))


def main():
    degree = 278
    width = 556
    h = F(234, 10000)
    u = F(1, 3500)
    rate = F(1, 700)

    # -log(1-exp(-2u)) <= log(1+1/(2u)) by exp(2u) >= 1+2u.
    log_upper = F(747, 100)
    power_lower = F(85, 2)
    assert exp_bounds(134 * h)[0] > 23
    assert exp_bounds(log_upper)[0] > 1 + 1 / (2 * u)
    assert power_lower**3 < degree**2

    # Energy divided by d is at most u + remainder/d. The positive
    # remainder uses 8.6/d^(2/3) <= 8.6/power_lower for all d >= 278.
    remainder = log_upper - u + 2 * h - F(3108, 1000) + F(86, 10) / power_lower
    assert remainder > 0
    e_lower = exp_bounds(F(1))[0]
    multiplier = 1 + (u + remainder / degree) / (e_lower * rate)

    # The reflection and height factors cost exp((width-1)(u+rate+2h/d)).
    exponent = (width - 1) * (u + rate + 2 * h / degree)
    norm_squared = width * exp_bounds(exponent)[1] * multiplier
    assert norm_squared < 92**2 < 94**2 < 97**2
    print("Width 556, degrees at least 278: squared norm bound < 92^2 < 94^2 < 97^2.")


if __name__ == "__main__":
    main()
