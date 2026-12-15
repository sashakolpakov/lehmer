"""Compare the omission polynomial of three equal parts with disjoint triples."""

from collections import Counter, defaultdict
from itertools import combinations


def expand_half(prime, values):
    # Exponents of u, v, y, z and t. Only the y and z exponents are modulo p.
    terms = {(0, 0, 0, 0, 0): 1}
    for value in values:
        product = defaultdict(int)
        for (u, v, y, z, t), count in terms.items():
            product[u, v, y, z, t + 1] += count
            product[u + 1, v, (y + value) % prime, z, t] += count
            product[u, v + 1, y, (z + value) % prime, t] += count
            product[u - 1, v - 1, (y - value) % prime, (z - value) % prime, t] += count
        terms = product
    return terms


def omission_polynomial(prime, values):
    cut = len(values) // 2
    left = expand_half(prime, values[:cut])
    right = expand_half(prime, values[cut:])
    coefficients = Counter()
    for (u, v, y, z, t), count in left.items():
        opposite = (-u, -v, -y % prime, -z % prime)
        for omitted in range(len(values) - cut + 1):
            matching = right.get((*opposite, omitted), 0)
            if matching:
                coefficients[t + omitted] += count * matching
    return coefficients


def enumerate_triples(prime, values):
    size = len(values)
    coefficients = Counter({size: 1})  # The three empty parts.
    for k in range(1, size // 3 + 1):
        same_sum = defaultdict(list)
        for positions in combinations(range(size), k):
            residue = sum(values[i] for i in positions) % prime
            mask = sum(1 << i for i in positions)
            same_sum[residue].append(mask)
        for masks in same_sum.values():
            for a, b, c in combinations(masks, 3):
                if not (a & b or a & c or b & c):
                    coefficients[size - 3 * k] += 6  # All orders of nonempty parts.
    return coefficients


def check(prime, multiplier, positions):
    values = [pow(multiplier, i, prime) for i in positions]
    coefficients = omission_polynomial(prime, values)
    assert coefficients == enumerate_triples(prime, values), (prime, multiplier, positions)

    sums = {0}
    for value in values:
        sums |= {(s + value) % prime for s in sums}
    omitted = min(coefficients)
    assert 2**omitted * ((omitted + 1) * len(sums)) ** 2 >= 3**omitted
    return dict(sorted(coefficients.items())), len(sums)


if __name__ == "__main__":
    checked = 0
    for prime in (3, 5, 7, 11):
        for multiplier in range(1, prime):
            for size in range(6):
                for positions in combinations(range(5), size):
                    check(prime, multiplier, positions)
                    checked += 1
    print(f"Checked all {checked} small prime, multiplier and mask combinations.")

    for prime, multiplier, positions in (
        (13, 2, tuple(range(7))),
        (17, 3, (0, 2, 3, 4, 7, 9, 11, 13, 15)),
        (11, 1, tuple(range(9))),
        (65537, 2, tuple(range((65537 - 1).bit_length()))),
    ):
        coefficients, count = check(prime, multiplier, positions)
        print(f"p={prime}, x={multiplier}, J={positions}: coefficients={coefficients}, Y={count}")
