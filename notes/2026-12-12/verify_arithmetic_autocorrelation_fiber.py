"""Count endpoints and all formal autocorrelations in one finite-field fiber."""

from collections import defaultdict


def main():
    prime = 2**89 - 1
    mark = 73305401628558440997814828
    target = 199493867912139053023799760
    width = 20
    forward = [pow(mark, j, prime) for j in range(width)]
    backward = [pow(mark, -j, prime) for j in range(width)]
    endpoints_by_profile = defaultdict(set)
    endpoints_with_other_samples = {0}
    word = value = inverse_value = word_count = 0
    for step in range(1, 1 << width):
        bit = step & -step
        index = bit.bit_length() - 1
        word ^= bit
        sign = 1 if word & bit else -1
        value = (value + sign * forward[index]) % prime
        inverse_value = (inverse_value + sign * backward[index]) % prime
        if value * inverse_value % prime == target:
            profile = tuple((word & (word >> j)).bit_count() for j in range(width))
            endpoints_by_profile[profile].add(value)
            word_count += 1
        else:
            endpoints_with_other_samples.add(value)

    assert word_count == 158
    assert len(endpoints_by_profile) == 26
    fibers = set(map(frozenset, endpoints_by_profile.values()))
    endpoints = frozenset.union(*fibers)
    assert len(endpoints) == 48
    assert endpoints.isdisjoint(endpoints_with_other_samples)
    maximal = [a for a in fibers if not any(a < b for b in fibers)]
    assert sorted(map(len, maximal)) == [10, 10, 14, 14]
    assert sum(map(len, maximal)) == len(frozenset.union(*maximal)) == len(endpoints)
    base = 259742206348199581326730777
    directions = (
        23634146020562055626715114,
        mark,
        365388284768705654827400065,
        445474668009467240710012289,
        504794407387326660928396100,
    )
    vertices = [base]
    for multiplier in directions:
        vertices += [v * multiplier % prime for v in vertices]
    cube = set(vertices)
    assert len(cube) == 32 and cube <= endpoints
    assert all(len(cube & group) == 8 for group in maximal)
    assert all(sum(v * y % prime in cube for v in cube) == 16 for y in directions)
    group_by_vertex = {v: i for i, group in enumerate(maximal) for v in group}
    crossing = [
        sum(
            group_by_vertex[vertices[mask]] != group_by_vertex[vertices[mask | (1 << i)]]
            for mask in range(len(vertices)) if not mask & (1 << i)
        )
        for i in range(len(directions))
    ]
    assert crossing == [0, 0, 16, 16, 16]
    print(f"Rank-five cube has 32 distinct endpoints. Forced profile changes by direction: {crossing}.")
    print("48 endpoints, 158 words, 26 formal profiles, exactly four profiles needed.")


if __name__ == "__main__":
    main()
