"""Exact finite checks of the linkage probabilities and modular signed gcd."""

from collections import defaultdict
from fractions import Fraction
from functools import reduce
from math import gcd


def trim(coefficients):
    result = list(coefficients)
    while result and result[-1] == 0:
        result.pop()
    return result


def remainder(left, right, prime):
    result = trim(left)
    inverse = pow(right[-1], -1, prime)
    while len(result) >= len(right):
        shift = len(result) - len(right)
        coefficient = result[-1] * inverse % prime
        for i, value in enumerate(right):
            result[i + shift] = (result[i + shift] - coefficient * value) % prime
        result = trim(result)
    return result


def polynomial_gcd(left, right, prime):
    while right:
        left, right = right, remainder(left, right, prime)
    inverse = pow(left[-1], -1, prime)
    return [value * inverse % prime for value in left]


def analyze(prime, mark, width):
    values = [pow(mark, i, prime) for i in range(width)]
    fibers = defaultdict(list)
    for bits in range(1 << width):
        endpoint = sum(step for i, step in enumerate(values) if (bits >> i) & 1)
        fibers[endpoint % prime].append(bits)

    common = []
    signed = set()
    primitive_period = 0
    linked_words = 0
    for words in fibers.values():
        components = [1 << i for i in range(width)]
        for i, word in enumerate(words):
            for other in words[:i]:
                positive, negative = word & ~other, other & ~word
                support = positive | negative
                if negative > positive:
                    positive, negative = negative, positive
                pair = positive, negative
                if pair not in signed:
                    signed.add(pair)
                    polynomial = [((positive >> j) & 1) - ((negative >> j) & 1)
                                  for j in range(support.bit_length())]
                    common = polynomial_gcd(common, [v % prime for v in polynomial], prime)

                # A proper balanced subpattern is exactly an intermediate word
                # of this fiber inside the Boolean box spanned by the pair.
                if any(w not in (word, other) and not ((w ^ word) & ~support)
                       for w in words):
                    continue
                sites = [j for j in range(width) if (support >> j) & 1]
                for j in sites[1:]:
                    primitive_period = gcd(primitive_period, j - sites[0])
                cluster = reduce(int.__or__, (components[j] for j in sites))
                for j in range(width):
                    if (cluster >> j) & 1:
                        components[j] = cluster
        if components[0] == components[-1]:
            linked_words += len(words)
    if common:
        measured = reduce(gcd, (j for j, c in enumerate(common) if j and c))
        assert measured == primitive_period
    else:
        assert primitive_period == 0
    return Fraction(linked_words, 1 << width)


def main():
    cases = products = 0
    for prime in (5, 7, 11, 13, 17, 19, 23, 29, 31):
        for mark in range(1, prime):
            rates = {}
            for width in range(2, 8):
                d = width - 1
                rates[d] = analyze(prime, mark, width)
                cases += 1
                for j in range(1, d):
                    assert rates[d] >= rates[j] * rates[d - j]
                    products += 1
    print(f"Verified {cases} modular gcd periods and {products} glued-word probability bounds.")


if __name__ == "__main__":
    main()
