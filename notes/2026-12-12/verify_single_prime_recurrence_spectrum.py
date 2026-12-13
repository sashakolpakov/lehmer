"""Compare all labeled word partitions over Q and in one prime cycle."""

from itertools import product
from math import gcd

from flint import fmpz_poly, nmod_poly


PRIME = 2**61 - 1
SEED = 2**28 + 5


def signed_hosts(width):
    for degree in range(1, width):
        for middle in product((-1, 0, 1), repeat=degree - 1):
            for constant in (-1, 1):
                yield [constant, *middle, 1]


def factor_catalogue(width, polynomial):
    factors = set()
    for host in signed_hosts(width):
        for factor, _ in polynomial(host).factor()[1]:
            factors.add(tuple(map(int, factor)))
    return factors


def partition(values):
    classes = {}
    return tuple(classes.setdefault(value, len(classes)) for value in values)


def native_partition(coefficients, width):
    modulus = fmpz_poly(list(coefficients))
    values = [fmpz_poly([])]
    power = fmpz_poly([1])
    variable = fmpz_poly([0, 1])
    for _ in range(width):
        values += [value + power for value in values]
        power = power * variable % modulus
    return partition(tuple(map(int, value)) for value in values)


def scalar_partition(coefficients, width):
    degree = len(coefficients) - 1
    sequence = [pow(SEED, i, PRIME) for i in range(degree)]
    while len(sequence) < width:
        block = sequence[-degree:]
        sequence.append(-sum(c * a for c, a in zip(coefficients, block)) % PRIME)
    values = [0]
    for term in sequence[:width]:
        values += [(value + term) % PRIME for value in values]
    return partition(values)


def small_totient_orders(width):
    return [
        q for q in range(1, 2 * width**2 + 1)
        if sum(gcd(a, q) == 1 for a in range(1, q + 1)) < width
    ]


def check(width):
    assert PRIME > width ** (3 * width)
    full = tuple(range(2**width))
    native = {full}
    for coefficients in factor_catalogue(width, fmpz_poly):
        if not fmpz_poly(list(coefficients)).is_cyclotomic():
            native.add(native_partition(coefficients, width))

    def modular_polynomial(coefficients):
        return nmod_poly(coefficients, PRIME)

    # These are the factors with forbidden orders in this particular prime.
    # Taking the factors of Phi_q tests exact order even when a proper divisor
    # of q has a different totient.
    forbidden = set()
    for q in small_totient_orders(width):
        polynomial = modular_polynomial(list(map(int, fmpz_poly.cyclotomic(q))))
        for factor, _ in polynomial.factor()[1]:
            forbidden.add(tuple(map(int, factor)))
    modular = {full}
    for coefficients in factor_catalogue(width, modular_polynomial) - forbidden:
        modular.add(scalar_partition(coefficients, width))

    assert native == modular, (width, len(native - modular), len(modular - native))
    minimum = min(max(classes) + 1 for classes in native)
    print(f"width {width}: {len(native)} distinct partitions, minimum support {minimum}")


if __name__ == "__main__":
    for word_width in range(2, 8):
        check(word_width)
