"""Check the finite threshold comparisons for the prime-root-index density."""

import sys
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
    print("Verified the crossing at widths 52 and 53 and all nine crossing intervals.")


if __name__ == "__main__":
    main()
