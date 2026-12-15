"""Check the finite threshold comparisons for the prime-root-index density."""

import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-13"))
from verify_finite_binary_support_minima import (
    GOLDEN,
    plastic_lexicographic_counts,
    support_sizes,
)


def main():
    plastic = [1] + plastic_lexicographic_counts(111)
    # The unrestricted minimum through 56 was proved in the linked census.
    minimum = [1] + support_sizes(GOLDEN, 8) + plastic[9:57]
    for width in range(1, 53):
        assert minimum[width] * 32**width > 45**width
    for width in range(53, 106):
        assert plastic[width] * 32**width < 45**width

    assert plastic[52:54] == [50_844_706, 67_376_948]
    assert (plastic[53] + 1) * 32**53 < 45**53

    # Two prescribed prime indices near this fraction isolate the cubic class.
    numerator, denominator = 1859, 97172
    shorter = 53 * numerator - denominator
    longer = denominator - 52 * numerator
    assert (shorter, longer) == (1355, 504)
    a, b = plastic[52:54]
    threshold = 45**denominator
    scale = 32**denominator
    assert scale * a**shorter * b**longer < threshold
    assert threshold < scale * (a + 1)**shorter * (b + 1)**longer

    # Natural-width exceptional exponent and the every-prime width constant.
    log_two_lower = Fraction(69, 100)
    log_base_upper = Fraction(1, 2048)
    measure_upper = Fraction(1, 2046)
    assert 2 * log_base_upper / log_two_lower < Fraction(1, 700)
    resultant_cost = log_base_upper * (log_base_upper + 2 * measure_upper)
    assert 980**2 * resultant_cost < log_two_lower
    width_floor = 10**27
    lane_limit = 465 * 10**22
    assert 465 * 2002 < 455 * 2048
    degree_loss = Fraction(12 * 13647, 2 * 867 * 334485)
    assert Fraction(1, 2000) - degree_loss > Fraction(1, 6000)
    assert measure_upper / 3 < Fraction(1, 6000)
    assert 27**12 > 10**17  # e > 27/10 gives log(10^5) < 12.
    # log(3 * width_floor) < 64 follows from e > 27/10.
    assert 27**64 > 3 * width_floor * 10**64
    assert Fraction(width_floor, lane_limit) > measure_upper * 64**3 / 2

    # At every crossing in the full interval, all earlier minima and one
    # complete propagation block are certified by exact integer powers.
    assert plastic[47] ** 2 > 2**47
    for h in range(47, 56):
        assert plastic[h + 1] ** h < plastic[h] ** (h + 1)
        for width in range(1, h + 1):
            assert minimum[width] ** h >= plastic[h] ** width
        for width in range(h + 1, 2 * h + 2):
            assert plastic[width] ** (h + 1) <= plastic[h + 1] ** width
    assert plastic[56] * 1000**56 < 1401**56
    print("Verified the crossing intervals, the cubic separation, and both disjointness bounds.")


if __name__ == "__main__":
    main()
