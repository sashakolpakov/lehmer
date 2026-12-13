"""Check angular multiplicities and the subset-sum bound using rational angles."""

from collections import Counter
from fractions import Fraction


def component_angles(vertices, mark, prime):
    remaining = set(vertices) - {0}
    inverse = pow(mark, -1, prime)
    angles = Counter()
    while remaining:
        seed = next(iter(remaining))
        start = seed
        while (start * inverse) % prime in remaining:
            start = (start * inverse) % prime
            if start == seed:
                break
        current = start
        length = 0
        while current in remaining:
            remaining.remove(current)
            current = (current * mark) % prime
            length += 1
        if current == start:
            for index in range(length):
                angles[Fraction(2 * min(index, length - index), length)] += 1
        else:
            for index in range(1, length + 1):
                angles[Fraction(index, length + 1)] += 1
    return angles


def check_prime(prime, width):
    cases = 0
    for mark in range(2, prime - 1):
        order = 1
        value = mark
        while value != 1:
            order += 1
            value = value * mark % prime
        vertices = {0}
        sizes = [1]
        power = 1
        for w in range(1, width + 1):
            vertices |= {(v + power) % prime for v in vertices}
            sizes.append(len(vertices))
            power = power * mark % prime
            if w < 2:
                continue
            angles = component_angles(vertices, mark, prime)
            assert sum(angles.values()) == len(vertices) - 1
            for m in range(2, min(order // 2, w) + 1):
                lower, upper = Fraction(1, 2 * m), Fraction(1, m)
                outer = sum(count for a, count in angles.items() if lower < a <= upper)
                total = sum(count for a, count in angles.items() if a <= upper)
                assert 4 * m * outer >= sizes[w - m + 2] - 1
                assert 3 * outer >= total
                cases += 1
    return cases


def check_paired_example():
    prime, mark, half_width = 5171, 27, 6
    assert all(prime % d for d in range(2, 72))
    squared = pow(mark, 2, prime)
    assert squared == 729
    for generator in (mark, squared):
        assert pow(generator, 235, prime) == 1
        assert all(pow(generator, 235 // q, prime) != 1 for q in (5, 47))
    support = {0}
    for site in range(half_width):
        term = pow(squared, site, prime)
        support |= {(a + term) % prime for a in support}
    assert len(support) == 38
    for multiplier, generator, size, angular_count in (
        (mark, mark, 1444, 80),
        (pow(squared, half_width, prime), squared, 402, 20),
    ):
        vertices = {(a + multiplier * b) % prime for a in support for b in support}
        assert len(vertices) == size
        angles = component_angles(vertices, generator, prime)
        assert sum(k for t, k in angles.items() if Fraction(1, 14) < t <= Fraction(1, 7)) == angular_count


if __name__ == "__main__":
    check_paired_example()
    primes = [7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
    cases = sum(check_prime(p, 12) for p in primes)
    print(f"Verified both annular inequalities in {cases} prime, mark, width and angle choices.")
