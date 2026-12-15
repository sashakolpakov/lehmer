"""Check the deletion argument, deterministic covering, and the repeated-period example."""

from itertools import combinations, product
from math import comb


def signed_relations(values, prime):
    for signs in product((-1, 0, 1), repeat=len(values)):
        active = frozenset(i for i, sign in enumerate(signs) if sign)
        if active and sum(sign * value for sign, value in zip(signs, values)) % prime == 0:
            yield active


def dissociated(values, prime):
    endpoints = {0}
    for value in values:
        translated = {(a + value) % prime for a in endpoints}
        if translated & endpoints:
            return False
        endpoints |= translated
    return True


def check_deletion(prime, multiplier, positions):
    values = [pow(multiplier, i, prime) for i in positions]
    relations = sorted(set(signed_relations(values, prime)), key=lambda s: (len(s), sorted(s)))
    removed = set()
    for support in relations:
        if removed.isdisjoint(support):
            removed.update(support)
    assert len(removed) <= max(map(len, relations), default=0)
    assert dissociated([value for i, value in enumerate(values) if i not in removed], prime)


def library_groups(k, u):
    width = (k + u - 1) // u
    groups = [range(i * width, (i + 1) * width) for i in range(2 * u)]
    assert len(groups) * width <= 4 * k
    for indices in combinations(range(2 * u), u):
        yield frozenset([site for i in indices for site in groups[i]][:k])


def check_cover(k, u):
    candidates = list(library_groups(k, u))
    assert len(candidates) == comb(2 * u, u) and all(len(sites) == k for sites in candidates)
    for deleted in combinations(range(4 * k), u):
        assert any(sites.isdisjoint(deleted) for sites in candidates)


def check_periodic_example():
    # 2 has order 5 modulo 31, and residues from one period only repeat at 0.
    values = [pow(2, i, 31) for i in range(10)]
    counts = [
        sum(dissociated(chosen, 31) for chosen in combinations(values, k))
        for k in range(11)
    ]
    assert counts == [2**k * comb(5, k) for k in range(5)] + [0] * 6
    return counts


if __name__ == "__main__":
    cases = 0
    for p in (5, 11, 17):
        for x in range(1, p):
            for sites in combinations(range(8), 5):
                check_deletion(p, x, sites)
                cases += 1
    for target in range(2, 7):
        for budget in range(1, min(4, target) + 1):
            check_cover(target, budget)
    print(f"Verified maximal deletion on {cases} prime, multiplier, and mask combinations.")
    print("Checked covering lists against every deletion set at the stated sample sizes.")
    print("Dissociated mask counts for two complete periods modulo 31:", check_periodic_example())
