"""Check the trace graphs of binary words at Lehmer's degree-ten Salem unit."""

from itertools import combinations

from verify_negative_binary_trace_pairs import LEHMER, power_traces


def colored_sides(neighbors, component_start):
    colors = {component_start: 0}
    pending = [component_start]
    while pending:
        vertex = pending.pop()
        for neighbor in neighbors[vertex]:
            color = 1 - colors[vertex]
            if neighbor in colors:
                assert colors[neighbor] == color
            else:
                colors[neighbor] = color
                pending.append(neighbor)
    return {v for v in colors if colors[v] == 0}, {v for v in colors if colors[v] == 1}


def has_matching(left_vertices, available_right, neighbors):
    if not left_vertices:
        return True
    vertex, *others = left_vertices
    return any(
        has_matching(others, available_right - {neighbor}, neighbors)
        for neighbor in neighbors[vertex] & available_right
    )


def check_width_eight():
    width = 8
    traces = power_traces(width - 1)
    words = [tuple(i for i in range(width) if bits & (1 << i)) for bits in range(2**width)]
    rows = [tuple(sum(traces[abs(i - j)] for i in word) for j in range(width))
            for word in words]
    diagonal = [sum(row[i] for i in word) for row, word in zip(rows, words)]
    null = [set() for _ in words]
    negative = []
    for i, j in combinations(range(len(words)), 2):
        trace = diagonal[i] + diagonal[j] - 2 * sum(rows[i][b] for b in words[j])
        if trace == 0:
            null[i].add(j)
            null[j].add(i)
        if trace < 0:
            negative.append((i, j))

    assert len(negative) == 4 and len({v for edge in negative for v in edge}) == 8
    remaining = {i for i, neighbors in enumerate(null) if neighbors}
    assert len(remaining) == 32 and sum(map(len, null)) == 64
    components = 0
    while remaining:
        left, right = colored_sides(null, min(remaining))
        assert len(left) == len(right) == 4
        assert has_matching(sorted(left), right, null)
        remaining -= left | right
        components += 1
    assert components == 4
    # Four disjoint negative edges need two colors. The null graph has a
    # 16-edge matching; one side in each component and all 224 isolated
    # vertices give a 240-clique in its complement.
    print("Width 8: negative trace needs 2 colors, nonzero trace needs 240.")


def check_prime_width():
    width = 6143
    denominator = 100000
    lower, upper = 117628, 117629

    def numerator(at):
        value = 0
        denominator_power = 1
        for coefficient in LEHMER:
            value = value * at + coefficient * denominator_power
            denominator_power *= denominator
        return value

    assert numerator(lower) < 0 < numerator(upper)
    assert (2 * width)**10 * upper**(width - 1) < 2**width * denominator**(width - 1)
    assert lower**6142 > 2**1425 * (1 + 2 * width) * denominator**6142
    assert denominator**3071 + 4 * width * upper**3071 < 2**734 * denominator**3071
    assert lower**6142 > 2**1280 * (1 + width) * (1 + 4 * width)**10 * denominator**6142
    print("Width 6143: norm transfer and all three chromatic or clique margins passed.")


if __name__ == "__main__":
    check_width_eight()
    check_prime_width()
