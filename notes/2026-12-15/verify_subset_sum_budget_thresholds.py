"""Check the arithmetic in the finite degree cutoffs for binary support budgets."""

from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_binary_support_through_48 import GOLDEN, plastic_lexicographic_counts, support_sizes
from verify_eventual_reciprocal_minimizers import THETA_LOWER, theta_upper
from verify_lehmer_plastic_support_crossover import HIGH, LOW


def basis_count(width, degree):
    blocks, tail = divmod(width, degree)
    return (blocks + 1) ** (degree - tail) * (blocks + 2) ** tail


def volume_bound(width):
    # The rational lattice-volume bound applies starting at width 236.
    constant = (Fraction(1001, 1000) ** 2 * LOW / (LOW - 1) ** 2
                * Fraction(16, 36497) * Fraction(32, 35) ** 8
                / (24 * Fraction(314, 100) ** 4))
    return constant * (width + Fraction(7, 10)) ** 8 * HIGH ** width


def main():
    counts = [1] + plastic_lexicographic_counts(56)
    counts[1:9] = support_sizes(GOLDEN, 8)
    assert all(a < b for a, b in zip(counts, counts[1:]))
    record = 0
    jumps = []
    for budget in range(1, 28):
        assert counts[-1] > 2 ** budget
        width = max(i for i, count in enumerate(counts) if count <= 2 ** budget)
        level = (width + budget - 1) // budget
        if level > record:
            jumps.append((budget, level, width))
            record = level
    assert jumps == [(1, 1, 1), (6, 2, 7), (27, 3, 55)]
    for slope, budget, excluded_degree in [(3, 186, 53), (4, 1281, 311)]:
        width = slope * budget + 1
        assert volume_bound(width) < 2 ** budget
        assert basis_count(width, excluded_degree) ** slope > 2 ** width
        assert basis_count(width, excluded_degree - 1) ** slope <= 2 ** width
    assert basis_count(5 * 256 + 1, 56) ** 5 > 2 ** (5 * 256 + 1)
    assert basis_count(5 * 257 + 1, 56) <= 2 ** 257
    for stretch, measure in [(3, Fraction(2521, 2000)), (4, Fraction(2379, 2000)),
                             (5, Fraction(1149, 1000))]:
        upper = theta_upper(measure ** 4 / 2)
        assert THETA_LOWER ** stretch > 4 * upper ** stretch
    assert LOW ** 5 > 2
    assert 23 ** 5 > 2 ** 22
    print("First record budgets 1, 6, 27; fourth by 186, fifth by 1281.")
    print("Sufficient algebraic degrees for the fourth and fifth records: 52 and 310.")
    print("A sixth record requires budget at least 257 and measure below 1149/1000.")


if __name__ == "__main__":
    main()
