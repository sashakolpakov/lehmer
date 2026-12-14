"""Certify absence of signed relations on periodic masks by rational interval bounds."""

from fractions import Fraction
from math import ceil

CUTOFF = 40
ROTATIONS = range(1, 11)


def derivative_bound(order):
    return order * (order * order - 1) // 3


def scaled_chebyshev(midpoint):
    """All sin(d theta)/sin(theta) at cos(theta)=midpoint, on one integer scale."""
    p, q = midpoint.numerator, midpoint.denominator
    scale = q ** (CUTOFF - 1)
    numerators = [0, 1]
    for _ in range(2, CUTOFF + 1):
        numerators.append(2 * p * numerators[-1] - q * q * numerators[-2])
    values = [0] + [abs(numerators[d]) * q ** (CUTOFF - d) for d in range(1, CUTOFF + 1)]
    return scale, values


def check_angles(radius):
    """Cover the full interval of angle cosines by certified dyadic intervals."""
    m, n = radius.numerator, radius.denominator
    weight_scale = n**CUTOFF
    weights = [m**j * n ** (CUTOFF - j) for j in range(CUTOFF + 1)]
    tail = radius ** (CUTOFF + 1) * (CUTOFF + 1 - CUTOFF * radius) / (1 - radius)**2
    tail_scaled = ceil(tail * weight_scale)
    sites = range(1, CUTOFF + 1)
    lipschitz = {
        k: weight_scale * derivative_bound(k)
        + sum(weights[j] * derivative_bound(abs(j - k)) for j in sites)
        for k in ROTATIONS
    }
    pending = [(0, 1)]
    accepted = 0
    max_depth = 0
    while pending:
        left, denominator = pending.pop()
        midpoint = Fraction(2 * left + 1, 2 * denominator)
        scale, values = scaled_chebyshev(midpoint)
        for k in ROTATIONS:
            partial_sum = sum(weights[j] * values[abs(j - k)] for j in sites)
            margin = weight_scale * values[k] - partial_sum - scale * tail_scaled
            if 2 * denominator * margin > scale * lipschitz[k]:
                accepted += 1
                max_depth = max(max_depth, denominator.bit_length() - 1)
                break
        else:
            if denominator >= 2**16:
                raise ArithmeticError(f"Uncertified interval around {midpoint}")
            pending.extend([(2 * left, 2 * denominator), (2 * left + 1, 2 * denominator)])
    return accepted, max_depth


def check_prefixes(period, residues):
    for width in range(period + 1):
        count = sum(i in residues for i in range(width))
        assert period * count >= len(residues) * width


def below_cutoff(value, length):
    return sum(value ** (-2*j - 1) for j in range(length)) > 1


def main():
    mask = (0, 1, 3)
    check_prefixes(5, mask)
    u, bound = Fraction(2, 3), Fraction(2931, 2000)
    for i in mask:
        series = sum(u**((i - h) % 5) for h in mask) / (1 - u**5)
        if i == 1:
            correlation_sq = u * ((1 - 2*u**5) / (1 - u**5))**2
            assert (series - correlation_sq/series)/u**2 == Fraction(618505, 134196)
            series = max(series - u, series - correlation_sq/series)
        assert series < bound**4 * u**2
    assert below_cutoff(bound, 2)
    print("period five Jensen and lag-one comparisons passed")

    mask = (0, 1, 2, 4, 5)
    check_prefixes(7, mask)
    u, bound = Fraction(7, 10), Fraction(39, 25)
    for i in mask:
        series = sum(u**((i - h) % 7) for h in mask) / (1 - u**7)
        assert series < bound**4 * u**2
    assert below_cutoff(bound, 3)
    print("period seven Jensen comparisons passed")

    mask = tuple(range(7))
    check_prefixes(9, mask)
    u, bound = Fraction(2, 3), Fraction(8, 5)
    for i in mask:
        series = sum(u**((i - h) % 9) for h in mask) / (1 - u**9)
        assert series < bound**4 * u**2
    assert below_cutoff(bound, 4)
    bound = Fraction(16119, 10000)
    assert 4*bound**4 > 27 and below_cutoff(bound, 5)
    print("period nine and full-mask Jensen comparisons passed")

    radius = Fraction(127, 200)
    assert below_cutoff(1/radius, 4)
    intervals, depth = check_angles(radius)
    print(f"full mask certified on {intervals} intervals, maximum depth {depth}")


if __name__ == "__main__":
    main()
