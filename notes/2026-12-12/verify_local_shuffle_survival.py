"""Enumerate ordinary and locally shuffled word collisions at a reciprocal mark."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations_with_replacement, permutations, product
from math import comb


def collision_count(values):
    return sum(count**2 for count in Counter(values).values())


def reordered_endpoints(words, powers, permutation, prime):
    coefficients = [powers[i] for i in permutation]
    return [sum(bit * value for bit, value in zip(word, coefficients)) % prime
            for word in words]


def check_blocks(length, words, powers, prime, ordinary, original_count):
    width = len(powers)
    blocks = [tuple(range(j, j + length)) for j in range(0, width, length)]
    joint_count = 0
    num_permutations = 0
    for parts in product(*(permutations(block) for block in blocks)):
        order = [i for part in parts for i in part]
        other = reordered_endpoints(words, powers, order, prime)
        joint_count += collision_count(zip(ordinary, other))
        num_permutations += 1
    survival = Fraction(joint_count, original_count * num_permutations)

    # Condition on the counts of each difference value in every block.
    orbit_size = Counter()
    returns = Counter()
    word_pairs_per_difference = {}
    constant_mass = 0
    for digits in product((-1, 0, 1), repeat=width):
        key = tuple(tuple(sorted(digits[i] for i in block)) for block in blocks)
        orbit_size[key] += 1
        copies = 2 ** digits.count(0)
        word_pairs_per_difference[key] = copies
        if all(part[0] == part[-1] for part in key):
            constant_mass += copies
        if sum(d * x for d, x in zip(digits, powers)) % prime == 0:
            returns[key] += 1
    assert Fraction(constant_mass, 4**width) == (
        Fraction(2**length + 2, 4**length) ** len(blocks)
    )
    from_types = sum(Fraction(word_pairs_per_difference[key] * count**2, orbit_size[key])
                     for key, count in returns.items())
    assert from_types / original_count == survival
    return survival


def adjacent_walsh_mass(powers, prime, original_count):
    pairs = len(powers) // 2
    mass = [Fraction(0) for _ in range(pairs + 1)]
    dense_return_count = 0
    zero_from_counts = Fraction(0)
    pair_types = tuple(combinations_with_replacement((-1, 0, 1), 2))
    for orbit in product(pair_types, repeat=pairs):
        unequal = [i for i, (a, b) in enumerate(orbit) if a != b]
        if 4 * len(unequal) < pairs:
            continue
        origin = sum(a * powers[2*i] + b * powers[2*i+1]
                     for i, (a, b) in enumerate(orbit))
        increments = [(orbit[i][1] - orbit[i][0]) * (powers[2*i] - powers[2*i+1])
                      for i in unequal]
        cube_size = 2**len(unequal)
        hits = []
        for bit_mask in range(cube_size):
            result = origin + sum(x for i, x in enumerate(increments) if bit_mask >> i & 1)
            if result % prime == 0:
                hits.append(bit_mask)
        copies = 2**sum((a == 0) + (b == 0) for a, b in orbit)
        dense_return_count += copies * len(hits)
        zero_from_counts += Fraction(copies * len(hits)**2, cube_size)
        for index in range(cube_size):
            transform = sum((-1)**((index & hit).bit_count()) for hit in hits)
            mass[index.bit_count()] += Fraction(copies * transform**2, cube_size * original_count)
    assert sum(mass) == Fraction(dense_return_count, original_count)
    assert mass[0] == zero_from_counts / original_count
    even_powers = powers[::2]
    rank = 0
    for mask in range(2**pairs):
        sites = [even_powers[i] for i in range(pairs) if mask >> i & 1]
        sums = {sum(v*b for v, b in zip(sites, bits)) % prime
                for bits in product((0, 1), repeat=len(sites))}
        if len(sums) == 2**len(sites):
            rank = max(rank, len(sites))
    selected = (rank + 15) // 16
    for k in range(pairs + 1):
        bound = Fraction(sum(comb(selected, j) for j in range(min(k, selected) + 1)),
                         2**selected)
        assert sum(mass[:k+1]) <= bound
    return mass


def check_thinning(words, powers, prime, ordinary):
    pairs = len(powers) // 2
    scalar = {}
    for mask in range(2**pairs):
        sites = [powers[2*j] for j in range(pairs) if mask >> j & 1]
        values = (sum(x * b for x, b in zip(sites, bits)) % prime
                  for bits in product((0, 1), repeat=len(sites)))
        scalar[mask] = Fraction(collision_count(values), 4**len(sites))
    for t in (Fraction(1, 4), Fraction(1, 2)):
        mask_mean = complement_mean = product_mean = joint_mean = Fraction(0)
        for mask, mask_return in scalar.items():
            complement_return = scalar[(2**pairs - 1) ^ mask]
            weight = t**mask.bit_count() * (1 - t)**(pairs - mask.bit_count())
            order = list(range(len(powers)))
            for j in range(pairs):
                if mask >> j & 1:
                    order[2*j], order[2*j+1] = order[2*j+1], order[2*j]
            other = reordered_endpoints(words, powers, order, prime)
            joint = Fraction(collision_count(zip(ordinary, other)), len(words)**2)
            assert joint <= mask_return * complement_return
            joint_mean += weight * joint
            mask_mean += weight * mask_return
            complement_mean += weight * complement_return
            product_mean += weight * mask_return * complement_return
        assert joint_mean <= product_mean <= mask_mean * complement_mean
        print("swap probability", t, "joint collision", joint_mean,
              "complementary-mask product bound", mask_mean * complement_mean)


def reflected_sums(words, powers, prime, ordinary, original_count):
    width = len(powers)
    masses = defaultdict(Fraction)
    for flips in product((False, True), repeat=width // 2):
        order = list(range(width))
        for i, flip in enumerate(flips):
            if flip:
                j = width - 1 - i
                order[i], order[j] = order[j], order[i]
        other = reordered_endpoints(words, powers, order, prime)
        joint = collision_count(zip(ordinary, other))
        masses[flips] = Fraction(joint, original_count)
    assert all(s == masses[tuple(not bit for bit in flips)] for flips, s in masses.items())
    assert min(masses.values()) < 1
    t = Fraction(1, width)
    return sum(s * t**sum(flips) * (1 - t)**(len(flips) - sum(flips))
               for flips, s in masses.items())


def main():
    prime, x = 503, 52
    width = prime.bit_length() - 1
    assert all(pow(x, i, prime) != 1 for i in range(1, 2 * width))
    powers = [pow(x, i, prime) for i in range(width)]
    words = list(product((0, 1), repeat=width))
    ordinary = reordered_endpoints(words, powers, range(width), prime)
    assert len(set(ordinary)) == 222
    count = collision_count(ordinary)
    reversed_values = reordered_endpoints(words, powers, reversed(range(width)), prime)
    assert collision_count(zip(ordinary, reversed_values)) == count
    for length in (2, 4):
        print(f"width {width}, blocks of length {length}, survival",
              check_blocks(length, words, powers, prime, ordinary, count))
    print("reflected-pair survival at t=1/8 and 7/8",
          reflected_sums(words, powers, prime, ordinary, count))
    print("dense-return spectral masses by degree",
          [str(value) for value in adjacent_walsh_mass(powers, prime, count)])
    check_thinning(words, powers, prime, ordinary)


if __name__ == "__main__":
    main()
