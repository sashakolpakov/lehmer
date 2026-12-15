# /// script
# dependencies = ["sympy"]
# ///
"""Check the characteristic-zero and prime-field collision masses at width five."""

from collections import Counter
from itertools import combinations
from math import comb

from sympy import Poly, Symbol, factorint


def check_example():
    width, weight = 5, 2
    variable = Symbol("T")
    positions = set(range(width))
    words = Counter()
    for left in combinations(sorted(positions), weight):
        for right in combinations(sorted(positions.difference(left)), weight):
            coefficients = [int(i in left) - int(i in right) for i in range(width)]
            first = next(i for i, c in enumerate(coefficients) if c)
            word = Poly.from_list(coefficients[first:][::-1], gens=variable).monic()
            words[word] += 1

    total = sum(words.values())
    assert total == comb(width, weight) * comb(width - weight, weight) == 30
    factors = {word: [a for a, _ in word.factor_list()[1]] for word in words}
    factor_counts = Counter()
    for word, count in words.items():
        for factor in factors[word]:
            factor_counts[factor] += count
    assert len(factor_counts) == 11

    # Any excess over the best single factor requires a common root of
    # two different factors modulo this prime.
    primes = set()
    for first, second in combinations(factor_counts, 2):
        primes.update(factorint(abs(int(first.resultant(second)))))

    discrepancy = Counter()
    for prime in sorted(primes):
        for x in range(1, prime):
            modular = sum(count for word, count in words.items() if word.eval(x) % prime == 0)
            largest_factor = max(
                (n for factor, n in factor_counts.items() if factor.eval(x) % prime == 0),
                default=0,
            )
            assert modular >= largest_factor
            discrepancy[prime] += modular * (modular - largest_factor)
    positive = {p: n for p, n in discrepancy.items() if n}
    assert positive == {5: 24, 7: 48, 11: 16}
    print(f"Ordered pairs: {total}. Nonzero discrepancy numerators over {total**2}: {positive}.")


if __name__ == "__main__":
    check_example()
