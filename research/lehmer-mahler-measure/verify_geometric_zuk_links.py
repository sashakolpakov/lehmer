"""Exact finite checks for geometric power links and their shortcut enlargements."""

from collections import deque
from fractions import Fraction
from math import isqrt


def link(p, labels):
    return {u: {v for v in labels if (u - v) % p in labels} for u in labels}


def connected(graph):
    reached = {next(iter(graph))}
    frontier = set(reached)
    while frontier:
        frontier = set.union(*(graph[u] for u in frontier)) - reached
        reached |= frontier
    return len(reached) == len(graph)


def raw_examples():
    # Golden ratio. Only bounded exponent differences occur in its native link.
    p, x, length = 65521, 6009, 12
    assert (x*x-x-1) % p == 0
    indices = {sign * pow(x, j, p) % p: j for sign in (-1, 1) for j in range(length)}
    graph = link(p, indices)
    assert len(graph) == 2*length and connected(graph)
    shifts = {abs(indices[u]-indices[v]) for u in graph for v in graph[u]}
    assert shifts == {1, 2}
    total_degree = sum(len(ns) for ns in graph.values())
    mean = Fraction(sum(indices[u]*len(ns) for u, ns in graph.items()), total_degree)
    squared_norm = sum(len(ns)*(indices[u]-mean)**2 for u, ns in graph.items())
    twice_energy = sum((indices[u]-indices[v])**2 for u in graph for v in graph[u])
    quotient = twice_energy/(2*squared_norm)
    assert quotient < Fraction(1, 2)
    print(f"Golden ratio, {len(graph)} link vertices: Rayleigh quotient {quotient}.")

    # A genuine reduction of Lehmer's reciprocal polynomial.
    p, x, length = 20_051_389_204_313, 113, 20
    assert all(p % q for q in range(2, isqrt(p)+1))
    assert (x**10+x**9-x**7-x**6-x**5-x**4-x**3+x+1) % p == 0
    labels = {sign * pow(x, j, p) % p for j in range(length) for sign in (-1, 1)}
    assert len(labels) == 2*length and not any(link(p, labels).values())
    pair = {}
    for u in labels:
        for v in labels:
            if (u+v) % p:
                key = (u+v) % p
                assert pair.setdefault(key, {u, v}) == {u, v}
    print("Lehmer reduction: no triangle or unpaired four-term relation.")


def free_shortcuts():
    p, x, dim = 65521, 10, 4
    units = [tuple(sign*int(i == j) for j in range(dim))
             for i in range(dim) for sign in (-1, 1)]
    vectors = set(units) | {tuple(a+b for a, b in zip(u, v)) for u in units for v in units}
    vectors.discard((0,) * dim)
    lifted = {sum(c*x**j for j, c in enumerate(v)) % p: v for v in vectors}
    assert 0 not in lifted and len(lifted) == len(vectors)
    graph = link(p, lifted)
    assert connected(graph)
    for u, neighbors in graph.items():
        for i in range(dim):
            assert 2*sum(lifted[v][i] for v in neighbors) == len(neighbors)*lifted[u][i]
    print(f"All {len(graph)} nonzero radius-two shortcuts have {dim} exact half modes.")


def fixed_field_diameters():
    p, x = 65521, 6009
    assert (x*x-x-1) % p == 0
    diameters = []
    for length in (4, 8, 12):
        steps = {sign*pow(x, j, p) % p for j in range(length) for sign in (-1, 1)}
        distances = [-1] * p
        distances[0] = 0
        queue = deque([0])
        while queue:
            u = queue.popleft()
            for step in steps:
                v = (u + step) % p
                if distances[v] == -1:
                    distances[v] = distances[u] + 1
                    queue.append(v)
        assert min(distances) == 0
        diameter = max(distances)
        assert 9 * diameter**2 * Fraction(5, 3)**length >= p
        diameters.append(diameter)
    assert diameters == [169, 62, 25]
    print(f"Golden-ratio reduction at 65521, lengths 4, 8, 12: diameters {diameters}.")


def complete_subgroup():
    p = 401
    group = {a*a % p for a in range(1, p)}
    m = len(group)
    assert m**4 >= 16*p**3 and p-1 in group
    steps = {z for z in group if (1-z) % p in group}
    degree = len(steps)
    # For a symmetric multiplicative Cayley graph, trace(A**8) equals
    # the group order times the number of length-eight returns at 1.
    walks = {1: 1}
    for _ in range(8):
        updated = dict.fromkeys(group, 0)
        for z, count in walks.items():
            for step in steps:
                updated[z*step % p] += count
        walks = updated
    nonconstant_moment = m*walks[1] - degree**8
    assert 0 <= 2**8 * nonconstant_moment < degree**8
    # Four arbitrary removals (two sign pairs) still pass the proven bound.
    assert (degree - 4*4)**2 > 4*p and degree > 4*4
    print(f"Index-two subgroup of order {m}: degree {degree}, "
          "eighth trace certifies the strict half threshold.")


if __name__ == "__main__":
    raw_examples()
    free_shortcuts()
    fixed_field_diameters()
    complete_subgroup()
