"""Verify the reversal matching and support at native width three and prime width nine."""

from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, factorial, isqrt


def components(edges):
    """Compute the two sides and the number of edges of each component."""
    neighbors = defaultdict(set)
    for left, right in edges:
        neighbors[(0, left)].add((1, right))
        neighbors[(1, right)].add((0, left))

    remaining = set(neighbors)
    while remaining:
        start = remaining.pop()
        component = {start}
        pending = [start]
        while pending:
            vertex = pending.pop()
            for neighbor in neighbors[vertex] - component:
                remaining.remove(neighbor)
                component.add(neighbor)
                pending.append(neighbor)
        left = {v for v in component if v[0] == 0}
        right = component - left
        yield len(left), len(right), sum(len(neighbors[v]) for v in left)


def biclique_statistics(edges, activity):
    matching = 0
    mean_dimers = Fraction(0)
    for left, right, count in components(edges):
        assert count == left * right
        rank = min(left, right)
        matching += rank
        weighted_counts = [comb(left, j) * comb(right, j) * factorial(j) * activity**j
                           for j in range(rank + 1)]
        mean_dimers += sum(j * value for j, value in enumerate(weighted_counts)) / sum(weighted_counts)
    return matching, mean_dimers


def native_matching(lanes):
    return sum(
        comb(lanes, a) * comb(lanes - a, b) * 4**(lanes-a-b) * 2**min(a, b)
        for a in range(lanes + 1) for b in range(lanes - a + 1)
    )


def check_native():
    # Coefficients in the basis (1, phi).
    powers = [(1, 0), (0, 1), (1, 1), (1, 2)]
    def sum_at(word, basis):
        return tuple(sum(row[c] for i, row in enumerate(basis) if word >> i & 1)
                     for c in range(2))
    edges = {(sum_at(w, powers[:3]), sum_at(w, powers[:3][::-1])) for w in range(8)}
    assert len(edges) == 8
    assert len({left for left, _ in edges}) == 7
    assert biclique_statistics(edges, Fraction(1, 8))[0] == native_matching(1) == 6
    four = {(sum_at(w, powers), sum_at(w, powers[::-1])) for w in range(16)}
    assert len({left for left, _ in four}) == 12
    assert sorted(components(four)) == [(1, 1, 1)] * 4 + [(2, 2, 3)] * 4
    assert native_matching(3) == 246


def check_prime():
    prime, width = 881, 9
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    assert width == prime.bit_length() - 1
    for x in (588, 439):
        y = pow(x, 3, prime)
        assert (y*y - y - 1) % prime == 0
        assert pow(x, 176, prime) == 1
        assert all(pow(x, 176//q, prime) != 1 for q in (2, 11))
        assert 176**3 > prime
        powers = [pow(x, i, prime) for i in range(width)]
        edges = {(0, 0)}
        for a, b in zip(powers, reversed(powers)):
            edges |= {((left+a) % prime, (right+b) % prime) for left, right in edges}
        assert len(edges) == 512
        support = len({left for left, _ in edges})
        squared_spectrum = Counter(left * right for left, right, _ in components(edges))
        assert squared_spectrum == {1: 64, 2: 96, 4: 48, 8: 8}
        matched, mean_dimers = biclique_statistics(edges, Fraction(1, 2**width))
        assert Fraction(99, 100) < mean_dimers < 1
        assert support == 7**3 and matched == native_matching(3)
        print(f"p={prime}, x={x}, width={width}, order=176, endpoints={support}, matching={matched}, "
              f"regularized count={float(mean_dimers):.8f}")


if __name__ == "__main__":
    check_native()
    check_prime()
