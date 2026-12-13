#!/usr/bin/env python3
"""Check dyadic splitting using scalar counts, binary fibers, and signed returns."""

from collections import Counter
from itertools import product
from math import isqrt


def support_size(base, length, prime):
    values = {0}
    power = 1
    for _ in range(length):
        values |= {(value + power) % prime for value in values}
        power = power * base % prime
    return len(values)


def evaluate(digits, base, prime):
    value = 0
    for digit in reversed(digits):
        value = (base * value + digit) % prime
    return value


def class_values(digits, base, stride, prime):
    return tuple(evaluate(digits[i::stride], base, prime) for i in range(stride))


def check_window(prime, root, length, stride, check_signed=False):
    quotient, remainder = divmod(length, stride)
    base = pow(root, stride, prime)
    scalar_size = support_size(root, length, prime)
    predicted = (support_size(base, quotient + 1, prime) ** remainder
                 * support_size(base, quotient, prime) ** (stride - remainder))
    assert scalar_size <= predicted

    # Compare the two labeled partitions. Every signed return is the
    # difference of two binary words (put its positive and negative sites apart).
    representative = {}
    tuples = set()
    split = True
    for word in product((0, 1), repeat=length):
        total = evaluate(word, root, prime)
        classes = class_values(word, base, stride, prime)
        tuples.add(classes)
        if representative.setdefault(total, classes) != classes:
            split = False
    assert (len(representative), len(tuples)) == (scalar_size, predicted)
    assert split == (scalar_size == predicted)

    if check_signed:
        for signed in product((-1, 0, 1), repeat=length):
            if evaluate(signed, root, prime) == 0 and any(
                class_values(signed, base, stride, prime)
            ):
                assert not split
                break
        else:
            assert split
    if not split:
        return "mixed return"
    return "split with returns" if scalar_size < 2**length else "no returns"


def check_native_example():
    # beta^4 is the golden ratio. Its square root has a negative real
    # conjugate, and the golden ratio has norm -1 in its quadratic field.
    # The two successive square roots therefore give minimal polynomial
    # T^8 - T^4 - 1. Reduce integer words on its power basis.
    prime, root, length = 7451, 2986, 11
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert (pow(root, 8, prime) - pow(root, 4, prime) - 1) % prime == 0
    assert pow(root, 745, prime) == 1 and all(
        pow(root, 745 // factor, prime) != 1 for factor in (5, 149)
    )
    assert (prime - 1) % 4 != 0
    residues = {}
    for word in product((0, 1), repeat=length):
        coefficients = list(word)
        for j in range(length - 1, 7, -1):
            coefficients[j - 4] += coefficients[j]
            coefficients[j - 8] += coefficients[j]
        native = tuple(coefficients[:8])
        residue = evaluate(word, root, prime)
        assert residues.setdefault(residue, native) == native
    assert len(set(residues.values())) == len(residues) == 7**3 * 4
    assert check_window(prime, root, length, 4) == "split with returns"
    return len(residues)


if __name__ == "__main__":
    counts = Counter()
    odd_order = Counter()
    signed_checks = 0
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 71)
    for prime in primes:
        for root in range(1, prime):
            order = next(e for e in range(1, prime) if pow(root, e, prime) == 1)
            for length in range(1, 10):
                stride = 1
                while stride <= length:
                    check_signed = length <= 5
                    case = check_window(prime, root, length, stride, check_signed)
                    counts[case] += 1
                    if order > 1 and order % 2 and stride > 1:
                        odd_order[case] += 1
                    signed_checks += check_signed
                    stride *= 2
    assert set(odd_order) == {"mixed return", "split with returns", "no returns"}
    for case, count in sorted(counts.items()):
        print(f"{case}: {count} windows ({odd_order[case]} nontrivial odd-order, stride > 1)")
    print(f"Direct ternary checks: {signed_checks}")
    print(f"Golden-ratio fourth root at p=7451: {check_native_example()} classes in 2048 words.")
    # At this prime the number of binary words already exceeds the field size.
    prime, root, length = 653491, 643304, 20
    assert all(prime % d for d in range(2, isqrt(prime) + 1))
    assert (prime - 1) % 4 == 2 and 2**length > prime
    order = (prime - 1) // 2
    assert order == 3**2 * 5 * 53 * 137 and pow(root, order, prime) == 1
    assert all(pow(root, order // d, prime) != 1 for d in (3, 5, 53, 137))
    base = pow(root, 4, prime)
    assert base == 593100 and (base**2 - base - 1) % prime == 0
    assert support_size(root, length, prime) == support_size(base, 5, prime)**4 == 160000
    print("At p=653491 the 1048576 width-20 words have exactly 20^4 distinct sums.")
