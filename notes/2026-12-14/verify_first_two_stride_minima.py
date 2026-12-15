"""Verify the finite comparisons in the first two prime-stride minima.

Usage: python3 verify_first_two_stride_minima.py [AllSmallMeasures_200.txt]
       [--minima BestByDegree_200.txt]. The shared reader checks pinned hashes.
"""

import argparse
from fractions import Fraction as Q
from math import comb, isqrt
from pathlib import Path

from verify_stable_degree_binary_cutoff import (
    LEHMER_UPPER, MINIMA, SALEM, SMALL, catalogue, squared_roots, trace_value,
)


LEHMER_LOWER = Q(117628, 100000)
SQRT_PLASTIC_LOWER = Q(11509, 10000)
SQRT_PLASTIC_UPPER = Q(11510, 10000)
EXCEPTIONS = {
    (1, 0, 0, 1, -1),
    (1, 0, 1, 1, 0, 1),
    (1, 1, 0, 0, 0, -1),
}


def salem_cost(t, q):
    return 256 * (2 + t**q + t**(-q))


def plastic_cost(s, q):
    # Here s is the square root of the plastic number.
    return (1 + s**(2*q)) * (1 + s**(-q))**2


def interior_trace_roots(half):
    # Homogenize the Chebyshev recurrence at j/64. Adjacent opposite signs
    # certify distinct roots in (-2, 2) even when a grid value is zero.
    signs = []
    for j in range(-128, 129):
        previous, current, value = 2, j, half[-1]
        for coefficient in reversed(half[:-1]):
            value = 64 * value + coefficient * current
            previous, current = current, j*current - 64**2*previous
        if value:
            signs.append(value > 0)
        elif abs(j) == 128:
            raise ValueError("Unexpected endpoint root")
    return sum(a != b for a, b in zip(signs, signs[1:]))


def check_measure(half, threshold):
    p = list(half + half[-2::-1])
    degree = len(p) - 1
    bounds = [comb(degree, j) for j in range(len(half))]
    num, den = threshold.numerator, threshold.denominator
    for step in range(18):
        if any(abs(c)*den > bound*num for c, bound in zip(p, bounds)):
            return
        if step < 17:
            p = squared_roots(p)
            num, den = num*num, den*den
    raise ValueError(f"No certificate of M > {threshold} for {half}")


def check_catalogues(all_path, minima_path):
    rows = [(d, h) for d, h in catalogue(SMALL, all_path) if d <= 44]
    minima = [(d, h) for d, h in catalogue(MINIMA, minima_path) if 46 <= d <= 54]
    assert len(rows) == len(set(rows)) == 944
    assert [d for d, _ in minima] == [46, 48, 50, 52, 54]
    assert (10, SALEM[10]) in rows
    seen = set()
    for _, half in rows:
        pairs = interior_trace_roots(half)
        if half in EXCEPTIONS:
            assert pairs >= 3
            check_measure(half, Q(5, 4))
            seen.add(half)
        else:
            assert pairs >= 4
            if half != SALEM[10]:
                check_measure(half, LEHMER_UPPER)
    assert seen == EXCEPTIONS
    for _, half in minima:
        check_measure(half, Q(123, 100))
    # Boyd's sole row in [1.3, 1.3248) through degree 10.
    assert interior_trace_roots((1, 1, 0, -1, 0, 0)) >= 3


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", nargs="?", type=Path)
    parser.add_argument("--minima", type=Path)
    args = parser.parse_args()
    check_catalogues(args.catalogue, args.minima)

    def trace_at(x):
        return trace_value(SALEM[10], x + 1/x)

    assert trace_at(LEHMER_LOWER) * trace_at(LEHMER_UPPER) < 0
    assert SQRT_PLASTIC_LOWER**6 - SQRT_PLASTIC_LOWER**2 - 1 < 0
    assert SQRT_PLASTIC_UPPER**6 - SQRT_PLASTIC_UPPER**2 - 1 > 0
    balanced_root = Q(10221, 10000)
    assert balanced_root**12 < Q(13, 10)
    primes = [q for q in range(11, 200) if all(q % i for i in range(2, isqrt(q)+1))]
    for q in primes:
        plastic_hi = plastic_cost(SQRT_PLASTIC_UPPER, q)
        plastic_lo = plastic_cost(SQRT_PLASTIC_LOWER, q)
        salem_hi = salem_cost(LEHMER_UPPER, q)
        if q <= 43:
            assert plastic_hi < salem_cost(LEHMER_LOWER, q)
            trial_hi = plastic_hi
        else:
            assert salem_hi < plastic_lo
            trial_hi = salem_hi
        assert trial_hi < Q(8, 5)**q
        assert trial_hi < 64*Q(5, 4)**q
        if q <= 53:
            assert trial_hi < 4*Q(13, 10)**q
            assert trial_hi < (balanced_root**q + balanced_root**(-q))**12

    assert salem_cost(LEHMER_UPPER, 47) < SQRT_PLASTIC_LOWER**94
    assert salem_cost(LEHMER_UPPER, 59) < Q(13, 10)**59
    assert salem_cost(LEHMER_UPPER, 131) < min(2**46, Q(123, 100)**131)
    assert salem_cost(LEHMER_UPPER, 199) < 2**56
    assert salem_cost(LEHMER_UPPER, 211) < 2**58
    assert 64*Q(5, 4)**59 > salem_cost(LEHMER_UPPER, 59)
    next_root = Q(1000905, 1000000)
    assert next_root**56 < Q(263, 250)
    assert (next_root**211 + next_root**(-211))**56 > salem_cost(LEHMER_UPPER, 211)
    print("Checked 944 complete-catalogue rows, five degree minima, and Boyd's extra row.")
    print("Certified the plastic branch through 43 and the Salem branch from 47 to 199.")
    print("At 211 a strict improvement requires degree 56 and measure below 263/250.")


if __name__ == "__main__":
    main()
