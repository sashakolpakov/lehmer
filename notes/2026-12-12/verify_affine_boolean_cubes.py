"""Enumerate binary affine subspaces inside three ordinary prime-cycle fibers."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt, prod


def endpoint_fibers(width, mark, prime):
    values = [0]
    for j in range(width):
        step = pow(mark, j, prime)
        values += [(value + step) % prime for value in values]
    fibers = defaultdict(set)
    for word, value in enumerate(values):
        fibers[value].add(word)
    return list(fibers.values())


def subspaces_through(word, fiber):
    """Generate once each linear space in the fiber translated to zero."""
    allowable = {other ^ word for other in fiber}
    first = frozenset({0})
    pending = [first]
    seen = {first}
    while pending:
        space = pending.pop()
        yield space
        for vector in allowable - space:
            extension = space | {vector ^ v for v in space}
            if extension <= allowable and extension not in seen:
                pending.append(extension)
                seen.add(extension)


def greedy_count(word, width, degree):
    offset = 0
    count = 0
    mask = (1 << (degree + 1)) - 1
    patterns = {(1 << degree) - 1, 1 << degree}
    while offset + degree < width:
        if (word >> offset) & mask in patterns:
            count += 1
            offset += degree + 1
        else:
            offset += 1
    return count


def renewal_cube_count(width, degree, q):
    counts = [1]
    for m in range(1, width + 1):
        total = 2 * counts[m - 1]
        for s in range(1, (m - 1) // degree + 1):
            total += (q - 1) * (2 ** s) * counts[m - degree * s - 1]
        counts.append(total)
    return counts[-1]


def renewal_dimension_tail(width, degree):
    """Extract the coefficients of the stated rational waiting-time law."""
    delay = Fraction(1, 2 ** degree)
    waiting = [Fraction(0)] * (width + 1)
    for n in range(1, width + 1):
        waiting[n] = waiting[n - 1]
        if n >= degree:
            waiting[n] -= delay * waiting[n - degree]
        if n == degree + 1:
            waiting[n] += delay
    current = [Fraction(1)] + [Fraction(0)] * width
    for _ in range(width // (degree + 1) + 2):
        yield sum(current)
        current = [
            sum(waiting[j] * current[n - j] for j in range(n + 1))
            for n in range(width + 1)
        ]


def check(degree, prime, mark, order, support, expected_histogram):
    width = prime.bit_length() - 1
    assert all(prime % j for j in range(2, isqrt(prime) + 1))
    assert next(j for j in range(1, prime) if pow(mark, j, prime) == 1) == order
    assert (mark ** degree - sum(mark ** i for i in range(degree))) % prime == 0
    fibers = endpoint_fibers(width, mark, prime)
    assert len(fibers) == support
    histogram = Counter()
    map_counts = Counter()
    for fiber in fibers:
        for word in fiber:
            dimensions = Counter(
                len(space).bit_length() - 1 for space in subspaces_through(word, fiber)
            )
            largest = max(dimensions)
            assert largest == greedy_count(word, width, degree)
            histogram[largest] += 1
            for k in (1, 2, 3):
                q = 2 ** k
                # Choose a surjection onto each possible image of dimension j.
                map_counts[k] += sum(
                    count * prod(q - 2 ** i for i in range(j))
                    for j, count in dimensions.items() if j <= k
                )
    assert sorted(histogram.items()) == list(enumerate(expected_histogram))
    for j, prediction in enumerate(renewal_dimension_tail(width, degree)):
        assert prediction * 2 ** width == sum(v for k, v in histogram.items() if k >= j)
    for k, count in map_counts.items():
        assert count == renewal_cube_count(width, degree, 2 ** k)
    print(f"d={degree}, p={prime}, x={mark}, endpoints={support}, "
          f"dimensions={expected_histogram}, affine maps={list(map_counts.values())}")


if __name__ == "__main__":
    check(2, 1031, 107, 103, 232, [20, 352, 588, 64])
    check(3, 1237, 409, 309, 600, [286, 642, 96])
    check(4, 1721, 278, 1720, 833, [652, 368, 4])
