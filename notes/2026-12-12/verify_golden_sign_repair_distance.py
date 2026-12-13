"""Verify the mean minimum edit distance to a ternary zero at the golden ratio."""

from collections import deque
from itertools import product

from sympy import Matrix, Rational, eye, zeros


# A state (a, b) represents a + b phi. Each edge consumes one ternary digit.
CARRIES = ((-1, 0), (-1, 1), (0, 0), (1, -1), (1, 0))
ORIGIN = CARRIES.index((0, 0))
EDGES = []
for a, b in CARRIES:
    outgoing = []
    for digit in (-1, 0, 1):
        target = (b + digit, a + b)
        if target in CARRIES:
            outgoing.append((CARRIES.index(target), digit))
    EDGES.append(outgoing)


def advance(costs, sign):
    """Subtract the new cost at zero so only relative costs become states."""
    updated = [None] * len(CARRIES)
    for source, cost in enumerate(costs):
        if cost is None:
            continue
        for target, digit in EDGES[source]:
            candidate = cost + int(digit != sign)
            if updated[target] is None or candidate < updated[target]:
                updated[target] = candidate
    increment = updated[ORIGIN]
    relative = tuple(None if cost is None else cost - increment for cost in updated)
    return relative, increment


def machine():
    initial = tuple(0 if i == ORIGIN else None for i in range(len(CARRIES)))
    index = {initial: 0}
    pending = deque([initial])
    transitions = []
    while pending:
        costs = pending.popleft()
        row = []
        for sign in (-1, 1):
            target, increment = advance(costs, sign)
            if target not in index:
                index[target] = len(index)
                pending.append(target)
            row.append((index[target], increment))
        transitions.append(row)
    return transitions


def check_short_words(transitions):
    for width in range(1, 8):
        returns = []
        for digits in product((-1, 0, 1), repeat=width):
            a, b = 0, 0
            for digit in digits:
                a, b = b + digit, a + b
            if a == b == 0:
                returns.append(digits)
        for word in product((-1, 1), repeat=width):
            state = cost = 0
            for sign in word:
                state, increment = transitions[state][int(sign == 1)]
                cost += increment
            expected = min(sum(x != y for x, y in zip(word, digits)) for digits in returns)
            assert cost == expected


def stationary_reward(transitions):
    count = len(transitions)
    adjacency = zeros(count)
    for source, row in enumerate(transitions):
        for target, _ in row:
            adjacency[source, target] += 1
    closed = []
    for component in adjacency.strongly_connected_components():
        members = set(component)
        if all(target in members for i in component for target, _ in transitions[i]):
            closed.append(component)
    assert count == 39 and len(closed) == 1 and len(closed[0]) == 36
    recurrent = closed[0]
    submatrix = adjacency.extract(recurrent, recurrent)
    basis = (submatrix.T - 2 * eye(len(recurrent))).nullspace()
    assert len(basis) == 1
    stationary = basis[0] / sum(basis[0])
    assert all(p > 0 for p in stationary)
    rewards = Matrix([Rational(sum(d for _, d in transitions[i]), 2) for i in recurrent])
    return stationary.dot(rewards)


if __name__ == "__main__":
    transitions = machine()
    check_short_words(transitions)
    reward = stationary_reward(transitions)
    assert reward == Rational(2931, 15661)
    print(f"39 reachable states, 36 recurrent states, mean distance per site = {reward}")
