"""Exact constant-term certificate for all reciprocal signed pentanomials."""

from collections import defaultdict
from fractions import Fraction
from math import factorial, gcd, lcm


def logarithm_majorant(order):
    """Return coefficients of sum_{h=1}^order (1-F²/25)^h/h, scaled."""
    digits = [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]
    base = defaultdict(int, {(0, 0): 25})
    for i, j in digits:
        for k, ell in digits:
            base[i + k, j + ell] -= 1

    denominator = 25**order * lcm(*range(1, order + 1))
    coefficients = defaultdict(int)
    power = {(0, 0): 1}
    for h in range(1, order + 1):
        next_power = defaultdict(int)
        for (i, j), value in power.items():
            for (k, ell), factor in base.items():
                next_power[i + k, j + ell] += value * factor
        power = next_power
        scale = denominator // (h * 25**h)
        for monomial, value in power.items():
            coefficients[monomial] += scale * value
    return coefficients, denominator


def minimum_constant_term(order):
    coefficients, denominator = logarithm_majorant(order)
    smallest = coefficients[0, 0]
    witness = None
    for j in range(1, 2 * order + 1):
        for k in range(j + 1, 2 * order - j + 1):
            if gcd(j, k) != 1:
                continue
            for sign in (-1, 1):
                total = coefficients[0, 0]
                for t in range(1, 2 * order // (j + k) + 1):
                    total += 2 * sign**t * coefficients[t * k, -t * j]
                if total < smallest:
                    smallest = total
                    witness = (j, k, sign)
    return Fraction(smallest, denominator), witness


if __name__ == "__main__":
    lower, witness = minimum_constant_term(16)
    expected = Fraction(
        308303982663518465340653093, 167805701494216918945312500
    )
    assert lower == expected and witness == (1, 2, -1)
    assert lower > Fraction(11, 6)
    assert sum(Fraction(11, 12) ** k / factorial(k) for k in range(9)) > Fraction(5, 2)
    # This second comparison gives the decimal bound with rational arithmetic.
    assert sum((lower / 2) ** k / factorial(k) for k in range(9)) > Fraction(1250, 499)
    print(f"Minimum {lower} at reduced frequencies and sign {witness}.")
    print("Every reciprocal signed pentanomial has Mahler measure below 1.996.")
