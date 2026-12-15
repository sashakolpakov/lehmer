"""Check the minimum ordinary subset-sum counts at widths 31 through 48.

Pass the compiled verify_small_measure_support_candidates.cpp as the argument.
All cardinality and threshold comparisons use integer or rational arithmetic.
"""

import argparse
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from math import comb, factorial
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-13"))
from verify_finite_binary_support_minima import (
    GOLDEN, PLASTIC, independent_set_bound, modular_sizes, plastic_lexicographic_counts, support_sizes,
)


def strengthened_block_bound(width, degree):
    """Independent subsets of full power bases, including extra tail singletons."""
    blocks, tail = divmod(width, degree)
    return ((blocks + 1) ** (degree - tail) * (blocks + 2) ** tail
            + tail * (blocks + 1) ** (degree - 2))


def certify_theta_comparison():
    # exp(64/25) > 25/2 and e < 68/25 by strict Taylor bounds.
    assert sum(Fraction(64, 25) ** k / factorial(k) for k in range(7)) > Fraction(25, 2)
    partial = sum(Fraction(1, factorial(k)) for k in range(7))
    assert partial + Fraction(8, 7 * factorial(7)) < Fraction(68, 25)
    inverse_e_lower = Fraction(25, 68)
    assert 1 + 2 * inverse_e_lower + 2 * inverse_e_lower**4 > Fraction(81, 46)
    assert Fraction(81, 46) / Fraction(27, 23) == Fraction(3, 2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enumerator", type=Path)
    args = parser.parse_args()
    certify_theta_comparison()
    plastic = plastic_lexicographic_counts(95)
    assert (plastic[46], plastic[47]) == (12_432_332, 16_479_802)
    assert all(plastic[n-1] ** 48 <= plastic[47] ** n for n in range(48, 96))
    widths = range(31, 49)
    remaining = {}
    for n in widths:
        target = plastic[n-1]
        assert 2**n > target and 3**n > 2**n * target
        for d in range(2, n):
            if max(independent_set_bound(n, d), strengthened_block_bound(n, d)) <= target:
                remaining.setdefault(d, []).append(n)
    assert max(remaining) == 8

    output = subprocess.run([args.enumerator.resolve()], check=True, capture_output=True, text=True)
    candidates = [tuple(map(int, row.split())) for row in output.stdout.splitlines()]
    assert len(set(candidates)) == len(candidates)
    assert Counter(len(p) - 1 for p in candidates) == {3: 2, 4: 3, 5: 9, 6: 21, 7: 27, 8: 64, 9: 90}

    # The enumerator prints descending monic coefficients. The earlier
    # subset-sum routines take coefficients in ascending order. Taking the
    # reciprocal or negating the roots preserves every support cardinality.
    descending = PLASTIC[::-1]
    reflected = tuple((-1)**j * a for j, a in enumerate(descending))
    def reciprocal(f):
        return tuple(f[-1] * a for a in f[::-1])

    plastic_rep = min(descending, reflected, reciprocal(descending), reciprocal(reflected))
    assert plastic_rep in candidates
    for candidate in candidates:
        degree = len(candidate) - 1
        if candidate == plastic_rep or degree not in remaining:
            continue
        relevant_widths = remaining[degree]
        largest = max(relevant_widths)
        lower = modular_sizes(candidate[::-1], largest, plastic[largest-1])
        for n in relevant_widths:
            if lower[n-1] <= plastic[n-1]:
                raise AssertionError((candidate, n, lower[n-1], plastic[n-1]))
    assert all(plastic[n-1] ** 2 > 2**n for n in range(31, 48))
    assert plastic[47] ** 2 < 2**48
    minima = [1] + support_sizes(GOLDEN, 8) + plastic[8:48]
    differences = [sum((-1)**(n-j) * comb(n, j) * minima[j] for j in range(n+1))
                   for n in range(len(minima))]
    scaled = [abs(e) * Fraction(4, 7)**n for n, e in enumerate(differences)]
    assert differences[47:] == [12_148_127_820, -9_057_718_911]
    assert max(scaled) == scaled[15] == 4560 * Fraction(4, 7)**15 < Fraction(26, 25)
    passing_samples = []
    for m in range(1, 7):
        divisor = factorial(8*m)
        numerator = sum((-m)**j * (divisor // factorial(j)) * minima[j] for j in range(8*m+1))
        if 2**m * abs(numerator) <= 3**m * divisor:
            passing_samples.append(m)
    assert passing_samples == [1, 2, 3, 4]

    # Ascending coefficients of the forward recurrence, the reverse of the
    # denominator of the reduced generating function of the plastic counts.
    denominator = (1, -3, 2, 1, 0, -2, 1, 0, 0, -2, 6, -4, -2, -1,
                   6, -1, -3, -2, 5, -2, 1, -3, 4, -3, 1, -1, 2, -1)
    recurrence = denominator[::-1]
    assert all(sum(c * minima[n+i] for i, c in enumerate(recurrence)) == 0
               for n in range(9, len(minima) - len(recurrence) + 1))
    n = 512
    assert 1 + 6 * n**9 * Fraction(33, 28)**n < Fraction(33, 25)**n
    print("Unique minimizing sign/inversion class at every width from 31 to 48: plastic.")
    print("Widths 31 through 48:", ", ".join(str(plastic[n-1]) for n in widths))
    print("The 48th width is the first below square-root growth, using the earlier widths 1–30.")
    print("The plastic upper bound at all widths 48 through 95 also passed.")


if __name__ == "__main__":
    main()
