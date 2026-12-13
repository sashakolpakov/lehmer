"""Enumerate the normalized signed five-term multiples of Lehmer's polynomial."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product


POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
EXPECTED = {
    (-5, -6, -7, 12),
    (-4, -5, -13, 15),
    (-3, -7, -11, 14),
    (-3, -6, -18, 19),
    (-2, -10, -11, 15),
    (-1, -13, -16, 19),
}


def encoded_powers(width, weight):
    degree = len(POLYNOMIAL) - 1
    powers = [(1,) + (0,) * (degree - 1)]
    for _ in range(width):
        previous = powers[-1]
        shifted = (0,) + previous[:-1]
        powers.append(tuple(a - previous[-1] * c for a, c in zip(shifted, POLYNOMIAL[:-1])))

    # Every reduced candidate of this weight has coefficients strictly between
    # -base and base. Evaluating at base therefore detects zero exactly.
    base = 1 + weight * max(abs(c) for vector in powers for c in vector)
    places = tuple(base**i for i in range(degree))
    return [sum(c * place for c, place in zip(vector, places)) for vector in powers]


def normalized_patterns():
    degree = len(POLYNOMIAL) - 1
    lower = Fraction(7, 6)
    assert sum(c * lower**i for i, c in enumerate(POLYNOMIAL)) < 0
    assert lower**110 > 5**degree
    # The native gap norm makes each of the four gaps smaller than 110.
    width = 4 * 110
    keys = encoded_powers(width, 5)

    pairs = defaultdict(list)
    for a, b in combinations(range(1, width + 1), 2):
        for sign_a, sign_b in product((-1, 1), repeat=2):
            key = sign_a * keys[a] + sign_b * keys[b]
            pairs[key].append((sign_a * a, sign_b * b))

    answers = set()
    for key, first_pairs in pairs.items():
        for a, b in first_pairs:
            for c, d in pairs.get(-keys[0] - key, ()):
                if abs(b) < abs(c):
                    answers.add((a, b, c, d))
    return answers


if __name__ == '__main__':
    actual = normalized_patterns()
    if actual != EXPECTED:
        raise AssertionError((sorted(actual - EXPECTED), sorted(EXPECTED - actual)))
    print(f'Checked all {len(actual)} normalized five-term signed patterns.')
