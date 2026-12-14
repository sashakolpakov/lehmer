"""Certify the support-count bound for every quadratic and cubic signed factor."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb


# Coefficients are in ascending order throughout.
# Each row gives P, the substitution stride k, the coefficients of G before
# substitution T -> T^k, the quotient bound and the deterministic state count.
CASES = [
    ((-1, -1, 1), 7, (-1, -29, 1), Fraction(53, 27), 3),
    ((-1, -1, 0, 1), 16, (-1, 5, -90, 1), Fraction(413, 83), 468),
    ((-1, 0, -1, 1), 6, (-1, 1, -10, 1), Fraction(27, 7), 32),
    ((-1, -1, -1, 1), 5, (-1, -1, -21, 1), Fraction(35, 18), 4),
    ((-1, 1, -2, 1), 8, (-1, 5, -90, 1), Fraction(197, 83), 7),
]

# The already classified cyclotomic quadratics. A reducible unit polynomial
# of degree two or three has a root +1 or -1.
CYCLOTOMIC_QUADRATICS = {(1, -1, 1), (1, 0, 1), (1, 1, 1)}


def stable(coefficients):
    """True exactly when all complex roots have modulus strictly less than 1."""
    while len(coefficients) > 1:
        first, last = coefficients[0], coefficients[-1]
        if abs(first) >= abs(last):
            return False
        coefficients = [
            last * coefficients[i] - first * coefficients[-1-i]
            for i in range(1, len(coefficients))
        ]
    return True


def canonical(coefficients):
    choices = []
    for q in (coefficients, coefficients[::-1]):
        for sign in (-1, 1):
            twisted = [v * sign**i for i, v in enumerate(q)]
            choices.append(tuple(v * twisted[-1] for v in twisted))
    return min(choices)


def classify():
    representatives = set()
    for d in (2, 3):
        bounds = [comb(d, i) * 2**(d-i) for i in range(1, d)]
        for middle in product(*(range(-b, b+1) for b in bounds)):
            for unit in (-1, 1):
                p = (unit, *middle, 1)
                if sum(p) == 0 or sum(v * (-1)**i for i, v in enumerate(p)) == 0:
                    continue
                if p in CYCLOTOMIC_QUADRATICS:
                    continue
                if all(stable([v << i for i, v in enumerate(q)]) for q in (p, p[::-1])):
                    representatives.add(canonical(p))
    return representatives


def quotient_bound(p, stride, short_multiple):
    degree = stride * (len(short_multiple) - 1)
    g = [0] * (degree + 1)
    g[::stride] = short_multiple
    gap = 2 * max(abs(v) for v in g) - sum(abs(v) for v in g)
    assert gap > 0 and p[-1] == 1
    quotient = [0] * (len(g) - len(p) + 1)
    for j in reversed(range(len(quotient))):
        quotient[j] = g[j + len(p) - 1]
        for i, v in enumerate(p):
            g[i+j] -= quotient[j] * v
    assert not any(g)
    return Fraction(sum(abs(v) for v in quotient), gap)


def reachable(start, neighbors):
    seen = {start}
    queue = [start]
    while queue:
        for v in neighbors[queue.pop()]:
            if v is not None and v not in seen:
                seen.add(v)
                queue.append(v)
    return seen


def support_automaton(p, cap):
    d = len(p) - 1
    zero = (0,) * d
    edges = {}
    reverse_edges = defaultdict(list)
    for window in product(range(-cap, cap + 1), repeat=d):
        past = sum(c * v for c, v in zip(p[1:], reversed(window)))
        destinations = []
        for digit in (0, -1, 1):
            next_coefficient = (digit - past) * p[0]
            target = None
            if abs(next_coefficient) <= cap:
                target = window[1:] + (next_coefficient,)
                reverse_edges[target].append(window)
            destinations.append(target)
        edges[window] = destinations

    allowed = reachable(zero, edges) & reachable(zero, reverse_edges)
    start = frozenset([zero])
    states = [start]
    indices = {start: 0}
    transitions = []
    for subset in states:
        row = []
        for digits in ((0,), (1, 2)):
            targets = frozenset(
                edges[v][i] for v in subset for i in digits if edges[v][i] in allowed
            )
            if not targets:
                continue
            if targets not in indices:
                indices[targets] = len(states)
                states.append(targets)
            # Two distinct symbols can go to the same target and must both count.
            row.append(indices[targets])
        transitions.append(row)
    return transitions, [int(zero in subset) for subset in states]


def certify():
    assert classify() == {row[0] for row in CASES}
    expected_at_32 = [2178309, 306831859, 70037029, 85626, 832040]
    for (p, stride, multiple, expected_bound, num_states), count32 in zip(CASES, expected_at_32):
        bound = quotient_bound(p, stride, multiple)
        assert bound == expected_bound
        transitions, v0 = support_automaton(p, bound.numerator // bound.denominator)
        assert len(v0) == num_states
        counts = [v0]
        for _ in range(91):
            prev = counts[-1]
            counts.append([sum(prev[j] for j in row) for row in transitions])
        assert counts[32][0] == count32
        assert all(v**42 <= 2**(41*n) for n, (v, *_) in enumerate(counts[:91]))
        assert all(end <= start * 2**41 for start, end in zip(counts[49], counts[91]))
        print(f"{p}: {num_states} states, S_32 = {count32}, all checks passed")


if __name__ == "__main__":
    certify()
