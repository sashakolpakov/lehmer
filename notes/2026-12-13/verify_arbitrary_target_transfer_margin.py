"""Verify the six-term count and rational margin for arbitrary-target transfer."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

from verify_minimal_five_term_patterns_at_lehmers_unit import POLYNOMIAL, encoded_powers


def count_six_term_patterns():
    lower = Fraction(7, 6)
    gaps = (10, 49, 71, 49, 10)
    for i, gap in enumerate(gaps, start=1):
        low, high = sorted((i, 6 - i))
        assert lower ** (gap + 1) > low**9 * high

    keys = encoded_powers(sum(gaps), 6)
    first_triples = defaultdict(list)
    for a in range(1, gaps[0] + 1):
        for b in range(a + 1, a + gaps[1] + 1):
            for s, t in product((-1, 1), repeat=2):
                first_triples[keys[0] + s * keys[a] + t * keys[b]].append(b)

    count = 0
    for c in range(3, sum(gaps[:3]) + 1):
        for d in range(c + 1, c + gaps[3] + 1):
            for e in range(d + 1, d + gaps[4] + 1):
                for s, t, u in product((-1, 1), repeat=3):
                    target = -(s * keys[c] + t * keys[d] + u * keys[e])
                    count += sum(1 for b in first_triples.get(target, ()) if 1 <= c - b <= gaps[2])
    return count


def verify_margin():
    k = Fraction(77, 10)
    z = Fraction(99, 1000)
    upper = Fraction(11763, 10000)
    assert sum(c * upper**i for i, c in enumerate(POLYNOMIAL)) > 0
    u = k * z
    a = 1 - upper / (1 + 2 * z)
    series_bound = sum(u**j / j for j in range(7, 61)) + u**61 / (61 * (1 - u))
    margin = a + a**2 / 2 - 12 * z**5 - 64 * z**6 - 2 * series_bound / k
    assert margin > Fraction(1, 2000)
    assert (1 + 2 / k) ** 3 < 2


if __name__ == "__main__":
    assert count_six_term_patterns() == 32
    verify_margin()
    print("Verified 32 six-term patterns, the 7.7 lower bound margin, and the sieve threshold.")
