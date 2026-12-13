"""Check a single ordinary product fiber at the marked 89-bit Mersenne prime."""

from functools import cache


@cache
def alternating_digits(length):
    """Support pairs from ordered factorizations, with the first digit on the left."""
    if length == 1:
        return ((frozenset({0}), frozenset({0})),)
    pairs = []
    for radix in range(2, length + 1):
        if length % radix:
            continue
        for left, right in alternating_digits(length // radix):
            first = frozenset(radix * j + i for j in right for i in range(radix))
            second = frozenset(radix * j for j in left)
            pairs.append((first, second))
    return tuple(pairs)


def main():
    prime = 2**89 - 1
    mark = 73305401628558440997814828
    width, length, shift = 88, 72, 51
    powers = [pow(mark, k, prime) for k in range(width)]
    product = powers[shift] * sum(powers[:length]) % prime
    pairs = set(alternating_digits(length))
    pairs.update((v, u) for u, v in tuple(pairs))
    assert len(pairs) == 152
    first_values = set()
    valid_pairs = 0
    for left, right in pairs:
        sums = [i + j for i in left for j in right]
        assert sorted(sums) == list(range(length))
        for i in range(shift + 1):
            j = shift - i
            if max(left) + i >= width or max(right) + j >= width:
                continue
            a = sum(powers[e + i] for e in left) % prime
            b = sum(powers[e + j] for e in right) % prime
            assert a * b % prime == product
            first_values.add(a)
            valid_pairs += 1
    assert product == 577656452734461833050072893
    assert valid_pairs == 5148
    assert len(first_values) == 4960
    print(f"{len(first_values)} distinct ordered pairs with product {product}.")


if __name__ == "__main__":
    main()
