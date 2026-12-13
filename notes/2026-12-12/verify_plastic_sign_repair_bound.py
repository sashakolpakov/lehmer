"""Certify an upper bound on ternary sign repair for the real root of X^3-X-1."""

from collections import deque
from itertools import product

import numpy as np


DIGITS = (-1, 0, 1)
ZERO = (0, 0, 0)
SCALE = 100_000
LOOKAHEAD = 16
ITERATIONS = 125


def successor(state, digit):
    a, b, c = state
    return c + digit, a + c, b


def predecessor(state, digit):
    a, b, c = state
    return b - a + digit, c, a - digit


def distances(start, move):
    distance = {start: 0}
    pending = deque([start])
    while pending:
        state = pending.popleft()
        for digit in DIGITS:
            target = move(state, digit)
            if target not in distance and max(map(abs, target)) <= 5:
                distance[target] = distance[state] + 1
                pending.append(target)
    return distance


def carry_graph():
    forward = distances(ZERO, successor)
    backward = distances(ZERO, predecessor)
    states = sorted(forward.keys() & backward.keys())
    index = {state: i for i, state in enumerate(states)}
    assert len(states) == 179
    for state in states:
        for digit in DIGITS:
            assert predecessor(successor(state, digit), digit) == state
    edges = np.array([[index.get(successor(s, digit), len(states)) for digit in DIGITS]
                      for s in states])
    assert np.all(np.any(edges < len(states), axis=1))
    return edges, index[ZERO], max(backward[s] for s in states)


def rounded_step(value, edges):
    """Rows are forecast words in binary order, with the current sign first."""
    # The missing-edge sentinel only competes with values below the checked bound.
    assert value.dtype == np.int32
    assert int(value.min()) > -100 * SCALE and int(value.max()) < 100 * SCALE
    expected = (value[::2] + value[1::2] + 1) // 2
    padded = np.pad(expected, ((0, 0), (0, 1)), constant_values=1000 * SCALE)
    minus, zero, plus = (padded[:, column] for column in edges.T)
    changed = SCALE + np.minimum(np.minimum(minus, zero), plus)
    return np.concatenate([np.minimum(minus, changed), np.minimum(plus, changed)])


def check_small_step(edges):
    """Compare the tensor calculation with direct enumeration on a short forecast."""
    width = 3
    count = len(edges)
    values = np.arange((1 << width) * count, dtype=np.int32).reshape(-1, count) ** 2
    result = rounded_step(values, edges)
    for word in product((0, 1), repeat=width):
        current = sum(bit << i for i, bit in enumerate(reversed(word)))
        lower = 2 * (current % (1 << (width - 1)))
        for state, outgoing in enumerate(edges):
            direct = min((digit != 2 * word[0] - 1) * SCALE
                         + (int(values[lower, target]) + int(values[lower + 1, target]) + 1) // 2
                         for digit, target in zip(DIGITS, outgoing) if target < count)
            assert result[current, state] == direct


def main():
    edges, origin, return_length = carry_graph()
    check_small_step(edges)
    value = np.zeros((1 << LOOKAHEAD, len(edges)), dtype=np.int32)
    for _ in range(ITERATIONS - 1):
        updated = rounded_step(value, edges)
        value = updated - updated[0, origin]
    difference = rounded_step(value, edges) - value
    upper = int(difference.max())
    assert upper == 9653
    print(f"{len(edges)} carries, {1 << LOOKAHEAD} forecasts, return length <= {return_length}")
    print(f"Certified mean repair distance per site <= {upper}/{SCALE}")


if __name__ == "__main__":
    main()
