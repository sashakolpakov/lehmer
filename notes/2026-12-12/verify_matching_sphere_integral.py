"""Check the pairing integral exactly on rational phase configurations."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import prod


def double_factorial(n):
    return prod(range(n, 0, -2))


def exact_integral(phases, t):
    # Coefficients before the common square roots on the three axes.
    coefficients = {(0, 0, 0): Fraction(1)}
    for cosine, sine in phases:
        updated = defaultdict(Fraction)
        for (i, j, k), value in coefficients.items():
            updated[i + 1, j, k] += value
            updated[i, j + 1, k] += value * cosine
            updated[i, j, k + 1] += value * sine
        coefficients = updated

    total = Fraction()
    for powers, value in coefficients.items():
        if any(power % 2 for power in powers):
            continue
        i, j, k = powers
        total += (
            value * (1 - t) ** (i // 2) * t ** ((j + k) // 2)
            * prod(double_factorial(power - 1) for power in powers)
        )
    return total / double_factorial(len(phases) - 1)


def pairing_average(phases, t):
    @cache
    def average(indices):
        if not indices:
            return Fraction(1)
        first, *rest = indices
        a, b = phases[first]
        total = Fraction()
        for offset, partner in enumerate(rest):
            c, d = phases[partner]
            weight = 1 - t + t * (a * c + b * d)
            total += weight * average(tuple(rest[:offset] + rest[offset + 1:]))
        return total / len(rest)

    return average(tuple(range(len(phases))))


def matchings(sites):
    if not sites:
        yield ()
        return
    first, *rest = sites
    for i, other in enumerate(rest):
        for tail in matchings(rest[:i] + rest[i + 1:]):
            yield ((first, other),) + tail


def verify_thinning():
    # Enumerate endpoint collisions and, independently, ternary relations
    # surviving a Bernoulli thinning of the pairs.
    q = Fraction(1, 3)
    t = 2 * q * (1 - q)
    retention = t / (2 * (1 - t))
    checks = 0
    for p, x in ((11, 2), (17, 4), (23, 5), (31, 3)):
        for n in (4, 6):
            for matching in matchings(list(range(n))):
                edges = [(pow(x, i, p), pow(x, j, p)) for i, j in matching]
                endpoint_mass = defaultdict(Fraction)
                for word in product(range(2), repeat=len(edges)):
                    endpoint = sum(edge[bit] for edge, bit in zip(edges, word)) % p
                    ones = sum(word)
                    endpoint_mass[endpoint] += q ** ones * (1 - q) ** (len(edges) - ones)
                collision = sum(mass * mass for mass in endpoint_mass.values())
                signed_count = sum(
                    retention ** sum(sign != 0 for sign in signs)
                    for signs in product((-1, 0, 1), repeat=len(edges))
                    if sum(sign * (a - b) for sign, (a, b) in zip(signs, edges)) % p == 0
                )
                assert collision == (1 - t) ** len(edges) * signed_count
                checks += 1
    return checks


def main():
    circle = [
        (Fraction(1), Fraction(0)), (Fraction(-1), Fraction(0)),
        (Fraction(3, 5), Fraction(4, 5)), (Fraction(-5, 13), Fraction(12, 13)),
    ]
    checks = 0
    # The answers are symmetric in the sites, so test multiplicities directly.
    for n in (2, 4, 6, 8):
        for a, b, c in product(range(n + 1), repeat=3):
            if a + b + c > n:
                continue
            counts = (a, b, c, n - a - b - c)
            phases = [value for value, count in zip(circle, counts) for _ in range(count)]
            norm_squared = sum((sum(z) / n) ** 2 for z in zip(*phases))
            for t in (Fraction(1, 4), Fraction(1, 2)):
                exact = pairing_average(phases, t)
                assert exact_integral(phases, t) == exact
                assert 0 <= exact <= (n + 1) * (1 - t * (1 - norm_squared)) ** (n // 2)
                checks += 1
    print(f"{checks} exact matching averages, spherical moments and finite upper bounds passed")


    print(f"{verify_thinning()} exact finite-field thinning identities passed")


if __name__ == "__main__":
    main()
