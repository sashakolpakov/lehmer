"""Certify the collision lower bound for the root of T^3 - T^2 - 1."""

from collections import deque
from fractions import Fraction


LOWER = Fraction(1465571, 10**6)
UPPER = Fraction(1465572, 10**6)
CUTOFF = Fraction(9, 4)
DEPTH = 32


def polynomial(value):
    return value**3 - value**2 - 1


def can_remain(state):
    """Enclose the real value at the unknown root using rational endpoints."""
    low = high = Fraction(state[0])
    for coefficient, power in zip(state[1:], (1, 2)):
        terms = (coefficient * LOWER**power, coefficient * UPPER**power)
        low += min(terms)
        high += max(terms)
    return low <= CUTOFF and high >= -CUTOFF


def transitions():
    zero = (0, 0, 0)
    frontier = deque([zero])
    seen = {zero}
    graph = {}
    while frontier:
        state = frontier.popleft()
        a, b, c = state
        row = []
        for difference, multiplicity in ((-1, 1), (0, 2), (1, 1)):
            successor = (c + difference, a, b + c)
            if can_remain(successor):
                row.append((successor, multiplicity))
                if successor not in seen:
                    seen.add(successor)
                    frontier.append(successor)
        graph[state] = row
    return graph


def main():
    assert 1 < LOWER < UPPER
    assert polynomial(LOWER) < 0 < polynomial(UPPER)
    assert 1 / (LOWER - 1) < CUTOFF
    graph = transitions()
    assert len(graph) == 55
    counts = dict.fromkeys(graph, 1)
    for _ in range(DEPTH):
        counts = {
            state: sum(weight * counts[other] for other, weight in row)
            for state, row in graph.items()
        }
    largest = max(counts.values())
    assert largest == 245918481727224
    assert largest**2 < 8**DEPTH
    print(f'{len(graph)} states, maximum weighted {DEPTH}-step count {largest}')
    print('The reciprocal collision growth rate exceeds the square root of two.')


if __name__ == '__main__':
    main()
