"""Certify a real interval without sixfold roots of signed power series."""

from fractions import Fraction as Q
from math import prod


FACETS = (
    (2, 8, 17, 29, 48), (4, 12, 23, 38, 60), (1, 5, 13, 26, 44),
    (0, 4, 12, 24, 43), (1, 7, 18, 33, 55), (0, 6, 16, 31, 54),
    (1, 10, 24, 40, 57), (3, 5, 11, 25, 47), (6, 13, 16, 25, 47),
    (0, 8, 22, 41, 62), (0, 6, 19, 37, 55), (0, 5, 20, 42, 81),
)


def tail_bound(roots, upper):
    def value(j):
        return prod(j - v for v in roots)

    start = max(roots) + 1
    total = sum(abs(value(j)) * upper**j for j in range(start))
    values = [value(start + j) for j in range(len(roots) + 1)]
    # Newton expansion of value(start+j), summed as a geometric series.
    for k in range(len(roots) + 1):
        assert values[0] > 0
        total += values[0] * upper**(start + k) / (1 - upper)**(k + 1)
        values = [b - a for a, b in zip(values, values[1:])]
    return total


def check_interval(lower, upper, depth=24):
    # In each inequality divide by z**n. Then the jth prefix weight is
    # z**(j-n), so evaluating its two endpoints gives valid rational bounds.
    tails = [tail_bound(roots, upper) for roots in FACETS]
    bounds = []
    for roots in FACETS:
        weights = [(0, 0)]
        for i in range(1, depth + 1):
            value = prod(-i - root for root in roots)
            ends = (value / lower**i, value / upper**i)
            weights.append((min(ends), max(ends)))
        bounds.append(weights)
    active = [(1,)]
    for n in range(1, depth + 1):
        survivors = []
        for word in active:
            for weights, tail in zip(bounds, tails):
                lo = hi = 0
                for j, digit in enumerate(word):
                    a, b = weights[n - j]
                    if digit == 1:
                        lo += a
                        hi += b
                    elif digit == -1:
                        lo -= b
                        hi -= a
                if lo > tail or hi < -tail:
                    break
            else:
                survivors.extend(word + (digit,) for digit in (-1, 0, 1))
        active = survivors
        if not active:
            return n
    raise AssertionError(f"Surviving prefix on {lower} to {upper}")


def lehmer(z):
    return z**10 + z**9 - z**7 - z**6 - z**5 - z**4 - z**3 + z + 1


if __name__ == "__main__":
    lo, hi = Q(8501371, 10000000), Q(8501372, 10000000)
    assert lehmer(lo) * lehmer(hi) < 0
    print("Sixfold roots excluded throughout", lo, "to", hi,
          "by length", check_interval(lo, hi))
