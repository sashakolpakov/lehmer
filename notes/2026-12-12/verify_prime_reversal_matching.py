"""Count matchings, cover vertices and matching roots for six binary powers."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb

from flint import fmpz_mat


def multiply(left, right):
    answer = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            answer[i + j] += a * b
    return answer


def components(adjacent):
    unseen = set(adjacent)
    while unseen:
        first = min(unseen)
        queue, found = [first], {first}
        for vertex in queue:
            for other in adjacent[vertex]:
                if other not in found:
                    found.add(other)
                    queue.append(other)
        unseen -= found
        yield sorted(found)


def matching_polynomial(graph, vertices):
    @lru_cache(None)
    def visit(rest):
        if not rest:
            return (1,)
        v = min(rest)
        missing = rest - {v}
        answer = list(visit(missing))
        for other in graph[v] & missing:
            child = visit(missing - {other})
            if len(answer) == len(child):
                answer.append(0)
            for j, count in enumerate(child):
                answer[j + 1] += count
        return tuple(answer)
    return visit(frozenset(vertices))


def matching_and_cover(graph):
    left = {v for v in graph if v[0] == 0}
    match_right = {}

    def augment(v, visited):
        for other in sorted(graph[v]):
            if other in visited:
                continue
            visited.add(other)
            if other not in match_right or augment(match_right[other], visited):
                match_right[other] = v
                return True
        return False

    for v in sorted(left):
        augment(v, set())
    queue = sorted(left - set(match_right.values()))
    reached = set(queue)
    for v in queue:
        if v in left:
            next_vertices = [w for w in graph[v] if match_right.get(w) != v]
        else:
            next_vertices = [match_right[v]] if v in match_right else []
        for w in next_vertices:
            if w not in reached:
                reached.add(w)
                queue.append(w)
    cover = (left - reached) | (reached - left)
    assert len(set(match_right.values())) == len(match_right)
    assert all(b in graph[a] for b, a in match_right.items())
    assert all(v in cover or w in cover for v in left for w in graph[v])
    return len(match_right), len(cover)


def squared_roots_above_half(coefficients):
    degree = len(coefficients) - 1
    # Coefficients of 2**degree * (t+1/2)**degree * Z(-1/(t+1/2)).
    shifted = [
        sum((-1)**j * coefficients[j] * comb(degree-j, i) * 2**(j+i)
            for j in range(degree-i+1))
        for i in range(degree+1)
    ]
    signs = [v > 0 for v in shifted if v]
    # By real-rootedness Descartes counts positive roots with multiplicity.
    return sum(a != b for a, b in zip(signs, signs[1:]))


def verify_signings():
    prime, x, width = 5, 2, 5
    pairs = {(0, 0)}
    for j in range(width):
        pairs |= {((u + pow(x, j, prime)) % prime, (v + pow(x, -j, prime)) % prime)
                  for u, v in pairs}
    edges = sorted(pairs)
    assert len(edges) == 12
    graph = defaultdict(set)
    for u, v in edges:
        graph[(0, u)].add((1, v))
        graph[(1, v)].add((0, u))
    assert matching_and_cover(graph) == (5, 5)
    histogram = Counter()
    for signs in product((-1, 1), repeat=len(edges)):
        signed = fmpz_mat(prime, prime)
        for (u, v), sign in zip(edges, signs):
            signed[u, v] = sign
        shifted = signed.transpose() * signed
        for i in range(prime):
            shifted[i, i] -= 1
        coefficients = shifted.charpoly().coeffs()
        kernel = next(i for i, value in enumerate(coefficients) if value)
        nonzero_signs = [value > 0 for value in coefficients if value]
        above = sum(a != b for a, b in zip(nonzero_signs, nonzero_signs[1:]))
        histogram[above + kernel] += 1
    assert histogram == {2: 512, 3: 2560, 4: 1024}
    print("Squared singular values at least one across all 4096 signings:", dict(histogram))


def main():
    prime, x, width = 71, 3, 6
    assert pow(x, 35, prime) == 1
    assert all(pow(x, 35//q, prime) != 1 for q in (5, 7))
    inverse = pow(x, -1, prime)
    pairs = {(0, 0)}
    for j in range(width):
        pairs |= {((u+pow(x, j, prime)) % prime, (v+pow(inverse, j, prime)) % prime)
                  for u, v in pairs}
    graph = defaultdict(set)
    for u, v in pairs:
        left, right = (0, u), (1, v)
        graph[left].add(right)
        graph[right].add(left)
    assert len(pairs) == 64 and len(graph) == 94
    assert matching_and_cover(graph) == (36, 36)
    counts, sizes = [1], []
    for vertices in components(graph):
        counts = multiply(counts, matching_polynomial(graph, vertices))
        sizes.append(len(vertices))
    assert len(counts) - 1 == 36 and counts[1] == len(pairs)
    total = sum(counts)
    mean = Fraction(sum(i * c for i, c in enumerate(counts)), total)
    root_count = squared_roots_above_half(counts)
    assert max(sizes) == 5
    assert total == 1349945170560000 and mean == Fraction(2263, 105)
    assert root_count == 34
    print("Largest component:", max(sizes))
    print("Total matchings:", total)
    print("Mean matching size:", mean)
    print("Squared positive matching roots strictly above 1/2:", root_count)


if __name__ == "__main__":
    main()
    verify_signings()
