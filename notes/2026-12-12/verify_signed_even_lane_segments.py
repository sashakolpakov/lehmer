"""Check the finite segment bounds for signed differences of binary even lanes."""

from collections import Counter
from itertools import product


def word_counts(mark, width, prime):
    counts = Counter({0: 1})
    power = 1
    for _ in range(width):
        updated = counts.copy()
        for start, multiplicity in counts.items():
            updated[(start + power) % prime] += multiplicity
        counts = updated
        power = power * mark % prime
    return counts


def lane_differences(counts, prime):
    differences = Counter()
    for left, left_count in counts.items():
        for right, right_count in counts.items():
            differences[(left - right) % prime] += left_count * right_count
    return differences


def chain_starts(differences, mark, prime, max_length):
    starts = set(differences) - {0}
    by_length = {1: starts}
    for length in range(2, max_length + 1):
        starts = {r for r in by_length[1] if r * mark % prime in starts}
        by_length[length] = starts
    return by_length


def direct_contrast_collisions(counts, mark, prime, length):
    outcomes = Counter()
    for row in product(counts, repeat=length):
        multiplicity = 1
        for point in row:
            multiplicity *= counts[point]
        contrasts = tuple((b - mark * a) % prime for a, b in zip(row, row[1:]))
        outcomes[contrasts] += multiplicity
    return sum(weight * weight for weight in outcomes.values())


def check_mark(prime, mark, width):
    lane = word_counts(mark * mark % prime, width, prime)
    differences = lane_differences(lane, prime)
    ordinary = len(word_counts(mark, 2 * width, prime))
    max_length = 2 * width + 2
    starts = chain_starts(differences, mark, prime, max_length)
    for seed_width in range(1, width + 1):
        small_lane = word_counts(mark * mark % prime, seed_width, prime)
        small_ordinary = len(word_counts(mark, 2 * seed_width, prime))
        length = 2 * (width - seed_width) + 2
        assert (1 + len(starts[length])) * small_ordinary >= len(small_lane) ** 2

    if width <= 3:
        length = 3
        common = sum(
            weight * differences[r * mark % prime] * differences[r * mark * mark % prime]
            for r, weight in differences.items()
        )
        assert common == direct_contrast_collisions(lane, mark, prime, length)

    if pow(mark, (prime - 1) // 2, prime) != prime - 1:
        return
    denominator = 4**width
    zero_weight = differences[0]
    for length in range(1, max_length):
        for sign in (1, prime - 1):
            selected = {r for r in starts[length] if pow(r, (prime - 1) // 2, prime) == sign}
            assert 2 * len(selected) >= len(starts[length + 1])
            mass = sum(differences[r] for r in selected)
            assert (2 * mass + zero_weight) * (ordinary * zero_weight) ** length >= denominator ** (length + 1)


def check_lehmer_seed():
    def even(y):
        return y**5 - y**3 - y**2 + 1

    def odd(y):
        return y**4 - y**3 - y**2 - y + 1

    # Interpolation checks this Bezout identity of degree at most eight.
    for y in range(9):
        a = -y**3 - y**2 + 2*y + 5
        b = y**4 + 2*y**3 - 4*y - 2
        assert a * even(y) + b * odd(y) == 3

    count = 0
    for prime in range(5, 400):
        if any(prime % q == 0 for q in range(2, 1 + int(prime**0.5))):
            continue
        for x in range(1, prime):
            y = x * x % prime
            if (even(y) + x * odd(y)) % prime:
                continue
            seed = odd(y) % prime
            assert seed != 0
            for width in (6, 7, 9):
                differences = lane_differences(word_counts(y, width, prime), prime)
                assert all(seed * pow(x, j, prime) % prime in differences
                           for j in range(2 * width - 10))
            count += 1
    return count


def main():
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    cases = 0
    for prime in primes:
        for mark in range(1, prime):
            for width in range(1, 5):
                check_mark(prime, mark, width)
                cases += 1
    reductions = check_lehmer_seed()
    print(f"Verified {cases} prime, mark, and lane-width cases.")
    print(f"Verified the Lehmer seed at all {reductions} marked reductions with 3 < p < 400.")


if __name__ == "__main__":
    main()
