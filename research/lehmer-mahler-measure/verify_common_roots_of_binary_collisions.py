"""Compare prefix overlap checks with full binary-word partitions in F_p."""

from itertools import product


def mask_value(mask, point, prime):
    """Evaluate the polynomial whose coefficient at j is bit j of mask."""
    value = 0
    for j in reversed(range(mask.bit_length())):
        value = (value * point + ((mask >> j) & 1)) % prime
    return value


def common_roots_by_width(prime, source, length):
    """Yield the nonzero collision-preserving multipliers at widths 0..length."""
    representatives = {0: 0}
    roots = set(range(1, prime))
    power = 1
    yield frozenset(roots)
    for j in range(length):
        extended = representatives.copy()
        for residue, mask in representatives.items():
            target = (residue + power) % prime
            with_bit = mask | (1 << j)
            if target not in representatives:
                extended[target] = with_bit
            elif len(roots) > 1:
                # Each half already respects old collisions. Only the overlaps
                # between the unshifted half and its translate add constraints.
                without_bit = representatives[target]
                roots = {
                    y for y in roots
                    if mask_value(with_bit, y, prime) == mask_value(without_bit, y, prime)
                }
        representatives = extended
        power = (power * source) % prime
        yield frozenset(roots)


def exhaustive_partitions(prime, width):
    """Evaluate every binary word directly and return its labels at each point."""
    words = list(product((0, 1), repeat=width))
    partitions = {}
    for point in range(1, prime):
        powers = [pow(point, j, prime) for j in range(width)]
        partitions[point] = [
            sum(bit * power for bit, power in zip(word, powers)) % prime
            for word in words
        ]
    return partitions


def verify_prime(prime, max_width):
    prefixes = {
        x: common_roots_by_width(prime, x, max_width) for x in range(1, prime)
    }
    for width in range(max_width + 1):
        partitions = exhaustive_partitions(prime, width)
        for source, labels in partitions.items():
            size = len(set(labels))
            # A joint label splits no source fiber exactly when its partition
            # has the same number of classes as that of the source alone.
            expected = {
                point for point, other_labels in partitions.items()
                if len(set(zip(labels, other_labels))) == size
            }
            actual = next(prefixes[source])
            assert actual == expected, (prime, width, source, actual, expected)
            assert source in actual
            if 2**width > prime > width:
                k = len(actual)
                assert (1 + width // k)**k <= prime, (prime, width, source, k)
    return (prime - 1) * (max_width + 1)


def main():
    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 41, 61)
    cases = sum(verify_prime(p, 8) for p in primes)
    roots = list(common_roots_by_width(61, 17, 7))
    assert all(roots[n] == {17, 43} for n in range(3, 7))
    assert roots[7] == {17}
    # 1 + T + T^4 + T^6 = T^5 at 17, while the difference is 37 at 43.
    left = 1 | (1 << 1) | (1 << 4) | (1 << 6)
    right = 1 << 5
    assert [(mask_value(left, y, 61) - mask_value(right, y, 61)) % 61
            for y in (17, 43)] == [0, 37]
    assert list(common_roots_by_width(41, 6, 3))[-1] == {6, 34}
    # Preservation can be one-way even when both partitions have collisions.
    assert 14 in list(common_roots_by_width(31, 3, 5))[-1]
    assert 3 not in list(common_roots_by_width(31, 14, 5))[-1]
    print(f"Matched all {cases} source/width partitions at {len(primes)} primes, widths 0..8.")
    print("At p=61, x=17 the common roots are {17, 43} at widths 3..6 and {17} at width 7.")


if __name__ == "__main__":
    main()
