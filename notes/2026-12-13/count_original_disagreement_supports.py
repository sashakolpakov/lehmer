# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.8"]
# ///
"""Count signed returns, minimal collision supports and a disjointness test
on the original short power list. Give the prime and multiplier in decimal.
The largest mask printed has distinct subset sums in the input prime field.
"""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd

from flint import fmpz


def signed_words(steps, prime):
    words = [(0, 0)]
    for index, step in enumerate(steps):
        bit = 1 << index
        additions = []
        for value, mask in words:
            additions.append(((value + step) % prime, mask | bit))
            additions.append(((value - step) % prime, mask | bit))
        words.extend(additions)
    return words


def signed_returns(steps, prime):
    split = len(steps) // 2
    left = defaultdict(list)
    for value, mask in signed_words(steps[:split], prime):
        left[value].append(mask)
    counts = Counter()
    for value, mask in signed_words(steps[split:], prime):
        for prefix in left.get(-value % prime, ()):
            counts[prefix | (mask << split)] += 1
    return counts


def dissociated_mask(width, counts):
    forbidden = bytearray(1 << width)
    minimal = []
    best = 0
    for mask in range(1, 1 << width):
        bits = mask
        while bits:
            bit = bits & -bits
            if forbidden[mask ^ bit]:
                forbidden[mask] = 1
                break
            bits ^= bit
        if forbidden[mask]:
            continue
        size = mask.bit_count()
        if mask in counts:
            minimal.append(mask)
            forbidden[mask] = 1
        elif size > best.bit_count():
            best = mask
    return best, minimal


def rotation_arc_masks(width):
    yield 0
    yield (1 << width) - 1
    for denominator in range(1, 2 * (width - 1) + 1):
        for numerator in range(denominator):
            if gcd(numerator, denominator) != 1:
                continue
            phases = defaultdict(int)
            for i in range(width):
                phases[i * numerator % denominator] |= 1 << i
            blocks = [phases[phase] for phase in sorted(phases)]
            for start in range(len(blocks)):
                mask = 0
                for length in range(len(blocks) - 1):
                    mask |= blocks[(start + length) % len(blocks)]
                    yield mask


def arc_certificate(width, minimal, keep):
    # Every score is scaled by the same integer to make comparisons exact.
    scale = keep.denominator**width
    weights = [int(scale * keep**t) for t in range(width + 1)]
    penalties = [0] * (1 << width)
    for support in minimal:
        penalties[support] = weights[support.bit_count()]
    for i in range(width):
        bit = 1 << i
        for mask in range(1 << width):
            if mask & bit:
                penalties[mask] += penalties[mask ^ bit]

    def score(mask):
        return mask.bit_count() * weights[1] - penalties[mask]

    arc = max(rotation_arc_masks(width), key=score)
    remaining = arc
    chosen = 0
    active = [support for support in minimal if support & arc == support]
    while remaining:
        bit = remaining & -remaining
        remaining ^= bit
        loss = sum(weights[(support & remaining).bit_count()]
                   for support in active if support & bit)
        if loss <= scale:
            chosen |= bit
        else:
            active = [support for support in active if not support & bit]
    for support in active:
        if support & chosen == support:
            chosen ^= support & -support
    return Fraction(score(arc), scale), chosen


def sites(mask, width):
    return [i for i in range(width) if mask & (1 << i)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prime", type=int)
    parser.add_argument("multiplier", type=int)
    parser.add_argument("--replicas", type=int, default=3)
    parser.add_argument("--arc-keep", type=Fraction, metavar="PROBABILITY",
                        help="also maximize the rotation-arc bound at this thinning probability")
    args = parser.parse_args()
    p = args.prime
    if p < 3 or not fmpz(p).is_prime():
        parser.error("expected an odd prime")
    if args.replicas < 2:
        parser.error("expected at least two replicas")
    if args.arc_keep is not None and not 0 < args.arc_keep <= 1:
        parser.error("the arc thinning probability must lie in (0, 1]")
    n = (p - 1).bit_length()
    width = n.bit_length() - 1
    x = args.multiplier % p
    if x == 0 or any(pow(x, j, p) == 1 for j in range(1, n)):
        parser.error("the multiplier does not have the required order")

    steps = [pow(x, i, p) for i in range(width)]
    counts = signed_returns(steps, p)
    histogram = Counter()
    for mask, count in counts.items():
        histogram[mask.bit_count()] += count

    def evaluate(weight):
        return sum(count * weight**size for size, count in histogram.items())

    half = Fraction(1, 2)
    c = evaluate(half) / 2**width
    t = half ** (args.replicas - 1)
    enhancement = evaluate(t / 2) / (c * (1 + t) ** width)
    best, minimal = dissociated_mask(width, counts)
    print(f"width = {width}")
    print(f"signed returns by support size (including empty) = {dict(sorted(histogram.items()))}")
    sizes = Counter(mask.bit_count() for mask in minimal)
    print(f"inclusion-minimal supports by size = {dict(sorted(sizes.items()))}")
    print(f"fair endpoint collision probability = {c}")
    print(f"distinguished-support enhancement with {args.replicas} replicas = {enhancement}")
    print("largest dissociated mask =", sites(best, width))
    if args.arc_keep is not None:
        bound, chosen = arc_certificate(width, minimal, args.arc_keep)
        print(f"rotation-arc lower bound at keep probability {args.arc_keep} = {bound}")
        print("rotation-arc selection =", sites(chosen, width))


if __name__ == "__main__":
    main()
