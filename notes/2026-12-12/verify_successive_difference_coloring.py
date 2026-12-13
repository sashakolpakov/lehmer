"""Verify the difference-coloring certificates at the eight-site prime mark."""

from itertools import combinations


PRIME = 257
MULTIPLIER = 3


def binary_sums(terms):
    endpoints = {0}
    for term in terms:
        endpoints |= {(a + term) % PRIME for a in endpoints}
    return endpoints


def unsigned(difference):
    return min(difference % PRIME, -difference % PRIME)


def component_parities(differences):
    neighbors = {d: set() for d in differences}
    for d in differences:
        other = unsigned(MULTIPLIER * d)
        if other in differences:
            neighbors[d].add(other)
            neighbors[other].add(d)
    labels = {}
    for root in sorted(differences):
        if root in labels:
            continue
        labels[root] = (root, 0)
        stack = [root]
        while stack:
            d = stack.pop()
            opposite = (root, 1 - labels[d][1])
            for other in neighbors[d]:
                if other in labels:
                    assert labels[other] == opposite
                else:
                    labels[other] = opposite
                    stack.append(other)
    return labels


def can_be_monochromatic(subset, labels):
    choices = {}
    for a, b in combinations(subset, 2):
        root, parity = labels[unsigned(a - b)]
        if choices.setdefault(root, parity) != parity:
            return False
    return True


def verify_signed_cancellation():
    prime, multiplier = 109, 8
    assert all(prime % divisor for divisor in range(2, 11))
    assert prime.bit_length() - 1 == 6
    squares = {a * a % prime for a in range(1, prime)}
    assert prime - 1 in squares and multiplier not in squares
    lane = (0, 1, 18, 19, 63, 64, 65)
    actual_lane = {0}
    for exponent in range(0, 6, 2):
        actual_lane |= {(a + pow(multiplier, exponent, prime)) % prime for a in actual_lane}
    assert set(lane) == actual_lane
    parts = [(0, 1, 64), (18, 63), (19, 65)]
    assert sorted(a for part in parts for a in part) == list(lane)
    assert all((a - b) % prime in squares for part in parts for a, b in combinations(part, 2))
    weights = (1, 1, 1, 1, 1, -1, 1)
    correlations = dict.fromkeys(range(prime), 0)
    for a, wa in zip(lane, weights):
        for b, wb in zip(lane, weights):
            correlations[(a - b) % prime] += wa * wb
    assert {(a - b) % prime for a in lane for b in lane} & squares == {
        sign * d % prime for sign in (1, -1) for d in (1, 45, 46)
    }
    assert all(correlations[d] == 0 for d in squares)
    assert sum(r * correlations[multiplier * d % prime] for d, r in correlations.items()) == 49
    assert sum(weights)**2 == 25 and 12 * 49 < 25**2 < 13 * 49


def main():
    verify_signed_cancellation()
    assert all(PRIME % divisor for divisor in range(2, 17))
    assert pow(MULTIPLIER, 128, PRIME) == PRIME - 1
    assert PRIME.bit_length() - 1 == 8
    squares = {a * a % PRIME for a in range(1, PRIME)}
    assert PRIME - 1 in squares and MULTIPLIER not in squares
    powers = [pow(MULTIPLIER, i, PRIME) for i in range(8)]
    lane = binary_sums(powers[::2])
    support = binary_sums(powers)
    assert len(lane) == 16 and len(support) == 185

    def legendre_edge(a, b):
        return (a - b) % PRIME in squares

    independent_parts = [[82, 224, 0], [9, 225, 215, 48], [40, 81, 91, 1],
                         [90, 216, 10, 49], [39]]
    complete_parts = [[0, 1, 9], [48, 40, 49], [10, 91, 39, 215],
                      [81, 90, 225, 82], [216, 224]]
    for edge, parts in [(False, independent_parts), (True, complete_parts)]:
        assert sorted(v for part in parts for v in part) == sorted(lane)
        assert all(legendre_edge(a, b) == edge for part in parts
                   for a, b in combinations(part, 2))
        assert max(map(len, parts)) == 4
        assert not any(all(legendre_edge(a, b) == edge for a, b in combinations(five, 2))
                       for five in combinations(lane, 5))
    cycle = {10, 39, 82, 90, 224}
    isolates = {9, 40}
    assert cycle | isolates <= lane and cycle.isdisjoint(isolates)
    assert all(sum(not legendre_edge(a, b) for b in cycle - {a}) == 2 for a in cycle)
    assert all(legendre_edge(a, b) for a in isolates for b in (cycle | isolates) - {a})
    # (2 + sqrt(5))^2 = 9 + 4 sqrt(5) is strictly between 17 and 18.
    assert 8**2 < 16 * 5 < 9**2

    differences = {unsigned(a - b) for a, b in combinations(lane, 2)}
    labels = component_parities(differences)
    assert len(differences) == 39 and len({r for r, _ in labels.values()}) == 28
    selected = {0, 1, 10, 39, 48, 49, 81, 82, 91, 215}
    assert selected <= lane and can_be_monochromatic(selected, labels)
    assert not any(can_be_monochromatic(part, labels) for part in combinations(lane, 11))
    certificate = {(a + MULTIPLIER * b) % PRIME for a in selected for b in selected}
    assert len(certificate) == 100 and certificate <= support
    print("Verified the signed cancellation at p=109 and 100 of 185 sums at p=257.")


if __name__ == "__main__":
    main()
