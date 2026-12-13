"""Exact moment pairings, short-cell lifts, and shifted dissociation checks."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import cos, cosh, exp, isclose, pi


def subset_sums(values, modulus):
    sums = {0}
    for value in values:
        sums |= {(old + value) % modulus for old in sums}
    return sums


def check_graph(p, x, n):
    powers = [pow(x, j, p) for j in range(n)]
    assert len(set(powers)) == n
    signed = [sign * g % p for g in powers for sign in (-1, 1)]
    frequencies = Counter(signed)
    exact_second = Fraction(sum(count**2 for count in frequencies.values()), 4)
    order = next(j for j in range(1, p) if pow(x, j, p) == 1)
    expected_second = Fraction(n, 2)
    if order % 2 == 0:
        expected_second += max(0, n - order // 2)
    assert expected_second == exact_second

    signed_pairs = Counter((a + b) % p for a, b in product(signed, repeat=2))
    pairings = 3 * (4 * exact_second) ** 2
    repeated = sum(count**4 for count in frequencies.values())
    all_four = sum(count**2 for count in signed_pairs.values())
    primitive = sum(
        1 for a, b, c in product(signed, repeat=3)
        for d in signed if (a + b + c + d) % p == 0
        and all((a + v) % p for v in (b, c, d))
    )
    assert all_four == pairings - 3 * repeated + primitive
    all_three = sum(count * frequencies[-g % p] for g, count in signed_pairs.items())

    cosines = [[cos(2 * pi * (xi * g % p) / p) for g in powers] for xi in range(p)]
    values = [sum(row) for row in cosines]
    for r, exact in ((2, exact_second), (3, Fraction(all_three, 8)),
                     (4, Fraction(all_four, 16))):
        assert isclose(sum(v**r for v in values) / p, float(exact), abs_tol=1e-8)

    b = max(k for k in range(n + 1) for indices in combinations(range(n), k)
            if len(subset_sums([powers[i] for i in indices], p)) == 1 << k)
    for sites in (range(n), range(0, n, 2), range(1, n, 3)):
        l = len(sites)
        for t in (-0.7, -0.2, 0.2, 0.7):
            empirical = sum(exp(t * sum(row[j] for j in sites)) for row in cosines) / p
            bound = cosh((2*n - 1) * t / b) ** (l*b / (2*n - 1))
            assert empirical <= bound + 1e-10
    return primitive


def check_cell_lifts():
    # Rows (-1-2X,1) and (-X-X^2,1) have determinant X^2-X-1.
    # A shift of the second cell by 3 has weight beta^3 = 1+2 beta.
    p = 1009
    roots = [x for x in range(p) if (x*x - x - 1) % p == 0]
    assert len(roots) == 2
    for x in roots:
        u = pow(x, 3, p)
        assert u == (1 + 2*x) % p == (x + x*x) % p
        for terms in ((u, -1, -x, -x), (u, -x, -x*x)):
            assert sum(terms) % p == 0
            assert all(sum(subset) % p for size in range(1, len(terms))
                       for subset in combinations(terms, size))
    return len(roots)


def main():
    samples = ((11, 2, 8), (13, 2, 6), (17, 3, 9), (23, 2, 9), (31, 3, 11))
    kinds = [check_graph(*sample) for sample in samples]
    roots = check_cell_lifts()
    print(f"{len(samples)} spectra, {3*len(samples)} exact moments, "
          f"{12*len(samples)} shifted Riesz bounds, {roots} cell lifts")
    print(f"Primitive signed four-term counts: {kinds}")


if __name__ == "__main__":
    main()
