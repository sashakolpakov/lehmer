"""Check the finite census for rational fractional-linear relations at measure 13/10."""

import argparse
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import factorial, gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-14"))
from verify_stable_degree_binary_cutoff import SMALL, catalogue


def coefficient_constant_squared(degree):
    return Fraction(512 * degree**2, 9 * (degree - 1) * (degree - 2))


def check_bounds():
    threshold = Fraction(13, 10)
    assert coefficient_constant_squared(8)**4 * threshold**6 < 12**8
    assert threshold**56 < (121 / coefficient_constant_squared(24))**24
    assert Fraction(2 * 31**2, 100) / threshold**4 > Fraction(13, 2)
    assert sum(Fraction(13, 2)**j / factorial(j) for j in range(19)) > 600
    assert (threshold**2 * Fraction(599, 601))**4 > 8


def signed_substitutions(table):
    sources = set()
    rows = [(d, h) for d, h in catalogue(SMALL, table) if d <= 22]
    assert len(rows) == 144
    for degree, half in rows:
        assert degree >= 8
        coefficients = half + half[-2::-1]
        for step in range(1, 22 // degree + 1):
            for sign in [-1, 1]:
                source = [0] * (degree * step + 1)
                source[::step] = [v * sign**i for i, v in enumerate(coefficients)]
                sources.add(tuple(source))
    assert len(sources) == 304
    return sources


def homogeneous_value(source, x, y):
    degree = len(source) - 1
    return sum(v * x**i * y**(degree-i) for i, v in enumerate(source) if v)


def candidate_matrices():
    for entries in product(range(-11, 12), repeat=4):
        a, b, c, e = entries
        if sum(map(abs, entries)) > 11 or a*e == b*c or gcd(*entries) != 1:
            continue
        if next(v for v in entries if v) < 0:
            continue
        if b == c == 0 and abs(a) == abs(e):
            continue
        if a == e == 0 and abs(b) == abs(c):
            continue
        yield entries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path,
                        help="local checksum-pinned AllSmallMeasures_200.txt")
    args = parser.parse_args()
    check_bounds()
    sources = signed_substitutions(args.table)
    signatures = defaultdict(set)
    for source in sources:
        signatures[len(source)-1].add(tuple(homogeneous_value(source, k, 1) for k in (2, 3)))
    matrices = list(candidate_matrices())
    assert len(matrices) == 5140
    for source in sources:
        degree = len(source) - 1
        @lru_cache(maxsize=None)
        def value(x, y):
            return homogeneous_value(source, x, y)
        for a, b, c, e in matrices:
            constant = value(-b, a)
            if constant != value(e, -c):
                continue
            assert constant
            second = value(2*e-b, a-2*c)
            third = value(3*e-b, a-3*c)
            if second % constant == third % constant == 0:
                assert (second // constant, third // constant) not in signatures[degree]
    print(f"No matches among {len(sources)} polynomials and {len(matrices)} nonstandard maps.")


if __name__ == "__main__":
    main()
