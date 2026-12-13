"""Check the first six-site run in the next-power direction at Lehmer's number."""

import argparse
from fractions import Fraction
from math import isqrt, prod


POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
DEGREE = len(POLYNOMIAL) - 1
LOW_MASKS = (100661, 4176689, 33423344)


def power_vectors(width):
    """Coordinates of 1 through T^width modulo the monic Salem polynomial."""
    powers = [(1,) + (0,) * (DEGREE - 1)]
    for _ in range(width):
        last = powers[-1]
        shifted = (0,) + last[:-1]
        powers.append(tuple(c - last[-1] * a for c, a in zip(shifted, POLYNOMIAL)))
    return powers


def word_value(mask, powers):
    chosen = [v for i, v in enumerate(powers) if mask & (1 << i)]
    return tuple(sum(v[j] for v in chosen) for j in range(DEGREE))


def check_six_endpoints(powers):
    width = 30
    full = (1 << width) - 1
    masks = LOW_MASKS + tuple(full ^ mask for mask in reversed(LOW_MASKS))
    values = [word_value(mask, powers[:width]) for mask in masks]
    for k, value in enumerate(values):
        assert all(b - a == k * step for a, b, step in zip(values[0], value, powers[width]))


def exclude_five_steps_at_width_29(powers):
    width = 29
    low = Fraction(1176280818, 10**9)
    high = Fraction(1176280819, 10**9)

    def evaluate(x):
        return sum(c * x**j for j, c in enumerate(POLYNOMIAL))

    # The Salem polynomial has exactly one root greater than one.
    assert evaluate(low) < 0 < evaluate(high)
    assert 5 < 1 / (high - 1) < 1 / (low - 1) < 6
    scale = 10**6
    weights = [int(scale * low**j) for j in range(width)]
    slack_upper = sum(high**j for j in range(width)) - 5 * low**width
    cutoff = int(scale * slack_upper) + width

    # An integer linear map of the power coordinates suffices for exclusion:
    # equality in the order implies equality of these integer images.
    place_values = [2 ** (14 * j) for j in range(DEGREE)]
    images = [sum(a * b for a, b in zip(v, place_values)) for v in powers]
    allowed = set()

    def collect(j, remaining, image):
        if j < 0:
            allowed.add(image)
            return
        collect(j - 1, remaining, image)
        if weights[j] <= remaining:
            collect(j - 1, remaining - weights[j], image + images[j])

    collect(width - 1, cutoff, 0)
    # The low endpoint and the digit complement of the high endpoint would
    # both be nonnegative words below the slack, adding up to this target.
    target = sum(images[:width]) - 5 * images[width]
    assert all(target - y not in allowed for y in allowed)
    return len(allowed)


def check_prime_window():
    """Count the entire support and all runs at one 30-bit prime by cyclic bitsets."""
    prime = 536871001
    x = 465031133
    width = prime.bit_length()
    factors = {2: 3, 5: 3, 67: 1, 2671: 1}
    for number in (prime, *factors):
        assert all(number % i for i in range(2, isqrt(number) + 1))
    order = prod(q**e for q, e in factors.items())
    assert order == 178957000 and pow(x, order, prime) == 1
    assert all(pow(x, order // q, prime) != 1 for q in factors)
    assert sum(c * pow(x, i, prime) for i, c in enumerate(POLYNOMIAL)) % prime == 0

    # Normalize by the next power to make the tested direction a single bit shift.
    mask = (1 << prime) - 1
    support = 1
    step = pow(x, -width, prime)
    for _ in range(width):
        translated = ((support << step) & mask) | (support >> (prime - step))
        support |= translated
        step = step * x % prime

    counts = []
    starts = support
    while starts:
        counts.append(starts.bit_count())
        starts &= (starts >> 1) | ((starts & 1) << (prime - 1))
    assert counts[0] == 51308436 and len(counts) == 13 and counts[-1] == 2
    print(f"Prime {prime}: {counts[0]} endpoints and two runs of maximal length 13.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", action="store_true", help="also run the 30-bit prime bitset check")
    args = parser.parse_args()
    powers = power_vectors(30)
    check_six_endpoints(powers)
    count = exclude_five_steps_at_width_29(powers)
    print(f"Verified six endpoints at width 30 and excluded width 29 using {count} images.")
    if args.prime:
        check_prime_window()
