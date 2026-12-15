# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Check the large-gcd test against exact word collisions and cyclotomic factors."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd

from flint import fmpz, fmpz_mat, fmpz_poly


def stripped_integer(short, radix):
    radix = fmpz(radix)
    modulus = abs(fmpz_poly(short)(radix))
    if modulus <= 1:
        return 1
    width = len(short)
    torsion = pow(radix, width, modulus)
    for j in range(1, 2 * width**2 + 1):
        difference = pow(radix, j, modulus) - 1
        torsion = torsion * pow(difference, width, modulus) % modulus
    return modulus // modulus.gcd(torsion)


def noncyclotomic_part(short):
    poly = fmpz_poly(short)
    if not poly:
        return fmpz_poly([1])
    result = fmpz_poly([1])
    for factor, multiplicity in poly.factor()[1]:
        if factor[0] != 0 and not factor.is_cyclotomic():
            result *= factor**multiplicity
    return result


def high_order_radix(short, n, limit):
    coeffs = list(fmpz_poly(short).coeffs())
    while coeffs and not coeffs[0]:
        coeffs.pop(0)
    if len(coeffs) < 2:
        return 2 ** (2*n**2)
    degree = len(coeffs) - 1
    companion = fmpz_mat([
        [int(i == j + 1) if j < degree-1 else -coeffs[i]//coeffs[-1]
         for j in range(degree)]
        for i in range(degree)
    ])
    identity = fmpz_mat([[int(i == j) for j in range(degree)] for i in range(degree)])
    base = 2
    power = identity
    for _ in range(limit):
        power = power * companion
        polynomial = (power-identity).charpoly()
        base *= abs(next(int(c) for c in polynomial.coeffs() if c))
    return fmpz(base) ** (2 * n**2)


def check_random_binary_sample():
    n, m = 8, 3
    radix = 2 ** (n*n)
    groups = Counter()
    for short in product((-1, 0, 1), repeat=m):
        # The pair of bits giving a zero difference can be 00 or 11.
        groups[stripped_integer(list(short), radix)] += 2 ** short.count(0)

    exact = 0
    factors = [fmpz_poly([-1, 1, 1]), fmpz_poly([-1, -1, 1])]
    word_collisions = Counter()
    for digits in product((-1, 0, 1), repeat=n):
        weight = 2 ** digits.count(0)
        word = fmpz_poly(list(digits))
        value = abs(int(word(radix)))
        for screen, multiplicity in groups.items():
            if gcd(value, screen)**2 > radix:
                exact += multiplicity * weight
        for j, factor in enumerate(factors):
            if not word % factor:
                word_collisions[j] += weight
    # Exactly two signed words realize each factor at width three.
    assert set(groups.values()) == {2, 4**m - 4}
    assert exact == 2*sum(word_collisions.values())
    print("Binary large-gcd probability at n=8:", Fraction(exact, 4**(n+m)))


def check_large_order():
    n = 8
    for short in ([1, 1, -1], [0, 1, 1, -1], [1, 1, -1, 1, 1, -1], [1, -1, -1, 1]):
        limit = 2*len(short)**2
        radix = high_order_radix(short, n, limit)
        screen = stripped_integer(short, radix)
        free = noncyclotomic_part(short)
        assert screen == free(radix)
        if screen == 1:
            continue
        for j in range(1, limit+1):
            assert screen.gcd(pow(radix, j, screen) - 1) == 1
        for word in (free, free * fmpz_poly([3, -5, 7]), fmpz_poly([2, -1, 3]), fmpz_poly([])):
            decision = screen.gcd(word(radix))**2 > radix
            assert decision == (free.gcd(word).degree() > 0)
    print("Large-order radices preserve the gcd decisions and remove all short orders.")


if __name__ == "__main__":
    check_random_binary_sample()
    check_large_order()
