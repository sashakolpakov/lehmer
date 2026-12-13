#!/usr/bin/env python3
"""Exact binary word counts and ordered-difference links at power preimages."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import prod


def golden_word_counts(stride, length):
    """Evaluate binary words on the power basis of X^(2b) = X^b + 1."""
    degree = 2 * stride
    zero = (0,) * degree
    power = (1,) + zero[1:]
    counts = Counter({zero: 1})
    for _ in range(length):
        shifted = Counter({
            tuple(a + b for a, b in zip(value, power)): count
            for value, count in counts.items()
        })
        counts.update(shifted)
        carry = power[-1]
        next_power = [carry, *power[:-1]]
        next_power[stride] += carry
        power = tuple(next_power)
    return counts


def check_golden_cube_root():
    # Over F_2, X^6 + X^3 + 1 has no monic factor of degree one, two or three.
    for divisor in range(2, 16):
        remainder = 0b1001001
        while remainder.bit_length() >= divisor.bit_length():
            remainder ^= divisor << (remainder.bit_length() - divisor.bit_length())
        assert remainder != 0
    assert len(golden_word_counts(1, 3)) == 7
    assert len(golden_word_counts(1, 4)) == 12

    for length in range(12):
        native = golden_word_counts(3, length)
        k, r = divmod(length, 3)
        blocks = [golden_word_counts(1, k + (j < r)) for j in range(3)]
        factored = {}
        for terms in product(*(block.items() for block in blocks)):
            values, counts = zip(*terms)
            # beta^j (u_j + v_j beta^3), j = 0, 1, 2.
            value = tuple(u for u, _ in values) + tuple(v for _, v in values)
            factored[value] = prod(counts)
        assert native == factored
        numerator = sum(c * c for c in native.values())
        assert numerator == prod(sum(c * c for c in block.values()) for block in blocks)
        assert sum(native.values()) == 2**length

    native = golden_word_counts(3, 11)
    assert len(native) == 1008
    for prime, root, size in [(101, 45, 101), (16001, 12826, 1008)]:
        assert (root**6 - root**3 - 1) % prime == 0
        reduced = Counter()
        for values, count in native.items():
            residue = sum(a * pow(root, j, prime) for j, a in enumerate(values)) % prime
            reduced[residue] += count
        powers = [pow(root, j, prime) for j in range(11)]
        direct = Counter(sum(a * b for a, b in zip(powers, bits)) % prime
                         for bits in product((0, 1), repeat=11))
        assert len(direct) == size and direct == reduced


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b))


def point_kernel(points):
    """K* K joint counts with one fixed endpoint and two independent draws."""
    joint = Counter()
    weights = Counter()
    for a in points:
        row = [difference(a, b) for b in points]
        weights.update(row)
        joint.update(product(row, repeat=2))
    return weights, joint


def reflected_counts(triples):
    """Count both choices of the shared endpoint in the ordered-pair walk."""
    edges = Counter()
    for a, b, c in triples:
        start = difference(a, b)
        edges[start, difference(a, c)] += 1
        edges[start, difference(c, b)] += 1
    return edges


def check_product(blocks):
    points = list(product(*blocks))
    assert all(tuple(sorted(b)) == tuple(sorted(min(b) + max(b) - x for x in b))
               for b in blocks)
    size = len(points)
    zero = (0,) * len(blocks)
    weights, gram = point_kernel(points)
    block_tables = [point_kernel([(x,) for x in b]) for b in blocks]
    with_repeats = reflected_counts(product(points, repeat=3))
    distinct = reflected_counts(permutations(points, 3))
    assert sum(with_repeats.values()) == 2 * size**3
    assert sum(distinct.values()) == 2 * size * (size - 1) * (size - 2)
    for s, weight in weights.items():
        for t in weights:
            actual = Fraction(with_repeats[s, t], 2 * size * weight)
            assert actual == Fraction(gram[s, t], size * weight)
            block_kernel = prod(
                Fraction(joint[(sj,), (tj,)], len(b) * marg[(sj,)])
                for b, sj, tj, (marg, joint) in zip(blocks, s, t, block_tables)
            )
            assert actual == block_kernel
            if s != zero and t != zero:
                no_repeats = Fraction(distinct[s, t], 2 * (size - 2) * weight)
                assert no_repeats == (size * actual - int(s == t)) / (size - 2)
    return len(weights)**2


if __name__ == "__main__":
    check_golden_cube_root()
    checks = sum(check_product(blocks) for blocks in [
        ((0, 1), (-1, 0, 1)),
        ((-4, -1, 1, 4), (1, 3), (0, 1)),
    ])
    print("Golden cube-root histograms agree at lengths 0 through 11.")
    print("At length 11 the native and modular support sizes are 1008, 101 and 1008.")
    print(f"Two product links passed every transition check ({checks} ordered pairs).")
