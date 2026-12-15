"""Certify the Pisot-measure minimum at all widths and the full minimum through 56.

Pass the compiled verify_small_measure_support_candidates.cpp as the argument.
"""
import argparse
import subprocess
import sys
from fractions import Fraction
from functools import lru_cache
from math import ceil, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_binary_support_through_48 import (
    GOLDEN, independent_set_bound, plastic_lexicographic_counts,
    strengthened_block_bound, support_sizes,
)

MEASURE_FLOOR = Fraction(69, 50)
SCALE = 10**6
THETA_ONE_LOWER = 1_772_600  # All theta bounds are in millionths.
PLASTIC_REP = (1, -1, 0, 1)
QUINTIC = (1, -1, 0, 1, -1, 1)
PLASTIC_SQUARE_ROOTS = {(1, 0, 0, 0, -1, 0, -1), (1, 0, -1, 0, 0, 0, 1)}


@lru_cache(maxsize=None)
def theta_at_grid(grid):
    """Upper bound for theta(grid/4096), rounded up to millionths."""
    t = Fraction(grid, 4096)
    assert t >= 1
    q = 1 / sum(t**j / factorial(j) for j in range(21))
    upper = 1 + 2 * (q + q**4 + q**9 / (1 - q**7))
    return ceil(upper * SCALE)


def theta_upper(t):
    return theta_at_grid(int(4096 * t))


def innovation_norms(poly, length):
    """Squared Gram-Schmidt lengths for consecutive shifts of the coefficient row."""
    corr = [sum(a*b for a, b in zip(poly, poly[j:])) for j in range(len(poly))]
    corr.extend([0] * length)
    coefficients = [Fraction(1)]
    error = Fraction(corr[0])
    yield error
    for i in range(1, length):
        reflection = -sum(c * corr[i-j] for j, c in enumerate(coefficients)) / error
        coefficients = [a + reflection*b for a, b in zip(coefficients + [0], [0] + coefficients[::-1])]
        error *= 1 - reflection**2
        assert error >= 1
        yield error


def kernel_beats(width, upper_factors, target):
    rank = len(upper_factors)
    denominator = SCALE ** (width-rank)
    for factor in upper_factors:
        denominator *= factor
    return THETA_ONE_LOWER**width > target * denominator


def modular_quintic_count():
    # Evaluation at 46 maps every native endpoint into this cyclic quotient.
    radix = 46
    modulus = abs(sum(c * radix**j for j,c in enumerate(reversed(QUINTIC))))
    mask = (1 << modulus) - 1
    bits, step = 1, 1
    for _ in range(49):
        bits |= ((bits << step) & mask) | (bits >> (modulus-step))
        step = (radix*step) % modulus
    return bits.bit_count()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enumerator", type=Path)
    args = parser.parse_args()
    run = subprocess.run([args.enumerator.resolve()], capture_output=True, text=True, check=True)
    polys = [tuple(map(int, row.split())) for row in run.stdout.splitlines()]
    assert len(set(polys)) == len(polys) == 216

    e_upper = sum(Fraction(1, factorial(j)) for j in range(11)) + Fraction(12, 11*factorial(11))
    assert (1 + 2/e_upper + 2/e_upper**4 + 2/e_upper**9) * SCALE > THETA_ONE_LOWER
    a = [1] + plastic_lexicographic_counts(209)
    gold = [1] + support_sizes(GOLDEN, 8)
    assert [gold[n]-a[n] for n in range(3,9)] == [-1,-2,-4,-5,-5,-2]

    # Submultiplicativity propagates the check on [105,209] to every later width.
    theta_floor = theta_upper(MEASURE_FLOOR**2)
    assert all(THETA_ONE_LOWER**n > a[n]*theta_floor**n for n in range(105,210))
    for n in range(49,105):
        assert kernel_beats(n, [theta_floor] * (n-7), a[n])
        assert kernel_beats(n, [theta_upper(Fraction(8,5)**2)] * n, a[n])
    for p in polys:
        d = len(p)-1
        if d >= 7 or p == PLASTIC_REP:
            continue
        first = [theta_upper(max(y, MEASURE_FLOOR**2)) for y in innovation_norms(p,16)]
        for n in range(49,105):
            assert kernel_beats(n, first + [theta_floor]*(n-d-len(first)), a[n]), (p,n)

    # Unrestricted widths 49..56. Use the exact norms without a measure hypothesis.
    for n in range(49,57):
        for d in range(10,n):
            assert max(independent_set_bound(n,d), strengthened_block_bound(n,d)) > a[n]
    survivors = set()
    for p in polys:
        d = len(p)-1
        first = [theta_upper(y) for y in innovation_norms(p,56-d)]
        if any(not kernel_beats(n, first[:n-d], a[n]) for n in range(49,57)):
            survivors.add(p)
    assert survivors == {PLASTIC_REP, QUINTIC} | PLASTIC_SQUARE_ROOTS
    assert all(a[n//2]*a[(n+1)//2] > a[n] for n in range(49,57))
    count = modular_quintic_count()
    assert count > a[56]
    print("Pisot-measure support series certified at every width.")
    print("Unrestricted minima at widths 49 through 56:", a[49:57])
    print("Quintic residues at width 49:", count)


if __name__ == "__main__":
    main()
