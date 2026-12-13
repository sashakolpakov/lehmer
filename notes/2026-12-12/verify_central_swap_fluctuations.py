"""Check the returning-orbit swap law exactly at a two-site rational return."""

from fractions import Fraction
from itertools import product


def main():
    prime = 131
    mark = 103
    width = prime.bit_length() - 1
    weights = [pow(mark, j, prime) for j in range(width)]
    full_order = next(i for i in range(1, prime) if pow(mark, i, prime) == 1)
    assert full_order == 130
    support = {
        sum(digit * w for digit, w in zip(bits, weights)) % prime
        for bits in product((0, 1), repeat=width)
    }
    assert len(support) == 107

    base = (-1, 1, -1, 0, 0, 1, -1)
    active = [j for j in range(width // 2) if base[2 * j] != base[2 * j + 1]]
    size = 1 << len(active)
    orientations = []
    for mask in range(size):
        word = list(base)
        for bit, j in enumerate(active):
            if mask & (1 << bit):
                a = 2 * j
                word[a], word[a + 1] = word[a + 1], word[a]
        orientations.append(sum(digit * w for digit, w in zip(word, weights)) % prime)

    returning = {i for i, value in enumerate(orientations) if value == 0}
    assert 0 in returning and 3 in returning
    assert pow(mark, 2, prime) in (2, prime - 2, pow(2, -1, prime), -pow(2, -1, prime) % prime)
    walsh_law = []
    for subset in range(size):
        amplitude = sum((-1) ** (subset & d).bit_count() for d in returning)
        walsh_law.append(Fraction(amplitude**2, size * len(returning)))
    assert sum(walsh_law) == 1

    for mask in range(size):
        correlation = sum(
            value * (-1) ** (mask & s).bit_count() for s, value in enumerate(walsh_law)
        )
        assert correlation == Fraction(sum((d ^ mask) in returning for d in returning), len(returning))
        center = [mask.bit_count() - 2 * (mask & s).bit_count() for s in range(size)]
        assert sum(z * weight for z, weight in zip(center, walsh_law)) == 0
        second_moment = sum(z**2 * weight for z, weight in zip(center, walsh_law))

        pairs = [
            (1 << i) | (1 << j)
            for i in range(len(active)) if (1 << i) & mask
            for j in range(i) if (1 << j) & mask
        ]
        total_partners = sum((d ^ pair) in returning for d in returning for pair in pairs)
        measured_variance = mask.bit_count() + Fraction(2 * total_partners, len(returning))
        assert second_moment == measured_variance
        if mask == 3:
            assert measured_variance == 4

    print(f"p={prime}, x={mark}, order={full_order}, ordinary sums={len(support)}")
    print(f"returning orientations={sorted(returning)}, Walsh masks checked={size}")
    print("The first two sites have exact centered second moment 4 at mask size 2.")


if __name__ == "__main__":
    main()
