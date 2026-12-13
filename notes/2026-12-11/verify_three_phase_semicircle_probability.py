"""Check the semicircle obstruction formula by an exact partition of the circle."""

from fractions import Fraction
from math import gcd


def sign_correlation(k, ell):
    divisor = gcd(k, ell)
    if (k // divisor) % 2 == 0 or (ell // divisor) % 2 == 0:
        return Fraction(0)
    return Fraction(divisor**2, k * ell)


def exact_obstruction_probability(u, v):
    # The configuration can change status only when a pair agrees or is antipodal.
    cuts = {Fraction(i, 2*k) for k in (u, v, v-u) for i in range(2*k+1)}
    cuts = sorted(cuts)
    mass = Fraction()
    for left, right in zip(cuts, cuts[1:]):
        t = (left + right) / 2
        a, b = sorted(((u*t) % 1, (v*t) % 1))
        if max(a, b-a, 1-b) < Fraction(1, 2):
            mass += right-left
    return mass


def main():
    checked = 0
    minimum = Fraction(1)
    for v in range(2, 51):
        for u in range(1, v):
            observed = exact_obstruction_probability(u, v)
            expected = (1-sign_correlation(u, v)+sign_correlation(u, v-u)
                        -sign_correlation(v, v-u)) / 4
            if observed != expected:
                raise ArithmeticError((u, v, observed, expected))
            minimum = min(minimum, observed)
            checked += 1
    if minimum != Fraction(1, 6):
        raise ArithmeticError(f"Unexpected minimum {minimum}")
    print(f"Verified {checked} offset pairs; the minimum obstruction probability is {minimum}.")


if __name__ == "__main__":
    main()
