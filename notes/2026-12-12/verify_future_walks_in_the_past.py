"""Exact finite checks for walks of future binary displacements in a prefix."""

from fractions import Fraction
from itertools import product


def ordinary_prefixes(mark, prime, width):
    prefixes = [{0}]
    power = 1
    for _ in range(width):
        previous = prefixes[-1]
        prefixes.append(previous | {(a + power) % prime for a in previous})
        power = power * mark % prime
    return prefixes


def number_of_starts(past, increments, prime):
    starts = past.copy()
    displacement = 0
    for step in increments:
        displacement = (displacement + step) % prime
        starts.intersection_update((z - displacement) % prime for z in past)
    return len(starts)


def check_field(prime, mark, widths):
    k = max(widths)
    n = max(k, prime.bit_length() - 1)
    words = ordinary_prefixes(mark, prime, n)
    sizes = [len(points) for points in words]
    past = [{a * pow(mark, -j, prime) % prime for a in points}
            for j, points in enumerate(words)]
    assert all(a <= b for a, b in zip(past, past[1:]))
    directions = [{(a - b) % prime for a in words[w] for b in words[w]} for w in widths]

    # A rational lower endpoint for the recurrence root keeps the check exact.
    low, high = Fraction(1), Fraction(2)
    for _ in range(18):
        mid = (low + high)/2
        if sum(mid**w - 1 for w in widths) <= 1:
            low = mid
        else:
            high = mid
    factors = [low**(n-a-k+1) for a in range(n-k+2)]
    checked = missing = 0
    for steps in product(*directions):
        counts = [number_of_starts(points, steps, prime) for points in past]
        assert counts == sorted(counts)
        for j in range(n-k+1):
            assert counts[j] >= (len(widths)+1)*sizes[j] - sum(sizes[j+w] for w in widths)
        q = counts[-1]
        for a, factor in enumerate(factors):
            assert sizes[-1] - q >= factor*(sizes[a]-q)
        checked += 1
        missing += q == 0
    return checked, missing


def lehmer(x):
    return x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1


def check_degree_ten():
    p = 2**89 - 1
    x = 73305401628558440997814828
    assert lehmer(x) % p == 0 and p.bit_length()-1 == 88
    low, high = Fraction(47, 40), Fraction(1177, 1000)
    assert lehmer(low) < 0 < lehmer(high)
    assert high**3 + 2*high < 4 and low**3 + low**2 > 3
    assert low > Fraction(7, 6) and high < Fraction(6, 5)
    assert 93**10 * high**90 < p
    ordinary = ordinary_prefixes(x, p, 13)
    assert len(ordinary[-1]) == 7658
    root_lower_bound = Fraction(11745594, 10000000)
    assert root_lower_bound**2 + root_lower_bound**3 < 3
    assert len(ordinary[-1])*root_lower_bound**73 > 966_000_000


if __name__ == "__main__":
    cases = absent = 0
    for p in (5, 7, 11, 13, 17, 19, 31):
        for mark in range(1, p):
            for widths in ((1,), (1, 1), (2, 1), (3, 2), (3, 1, 1)):
                count, missing = check_field(p, mark, widths)
                cases += count
                absent += missing
    check_degree_ten()
    assert 0 < absent < cases
    print(f"Passed {cases} finite walks, including {absent} absent walks, and the width-88 growth certificate.")
