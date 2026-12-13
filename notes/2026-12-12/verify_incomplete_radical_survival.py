"""Check every nonzero survival count for incomplete radical blocks of the golden ratio."""

from itertools import product
from math import prod


def multiply_phi(point):
    a, b = point
    return b, a+b


def multiply_radical(point):
    return (multiply_phi(point[-1]),) + point[:-1]


def binary_sets(width):
    sets = [{(0, 0)}]
    for _ in range(width):
        dilated = {multiply_phi(p) for p in sets[-1]}
        sets.append(dilated | {(a+1, b) for a, b in dilated})
    return sets


def run_counts(points, move, horizon):
    current = points
    counts = [len(current)]
    for _ in range(horizon):
        current = {move(p) for p in current} & points
        counts.append(len(current))
    return counts


def check(q, m):
    A = binary_sets(m+1)
    horizon = (m+3)*q
    base_counts = dict(enumerate(run_counts(A[m], multiply_phi, horizon//q+1)))
    base_counts[-1] = len(A[m+1])
    for r in range(q):
        axes = [A[m+1] if j<r else A[m] for j in range(q)]
        points = set(product(*axes))
        assert len(points) == prod(map(len,axes))
        counts = run_counts(points, multiply_radical, horizon)
        for s, observed in enumerate(counts):
            t, e = divmod(s-r, q)
            expected = base_counts[t]**(q-e) * base_counts[t+1]**e
            assert observed == expected, (q,m,r,s,observed,expected)
            if s <= r:
                assert observed*len(A[m+1])**s == len(points)*len(A[m])**s
        for s in range(min(r,q-r)+1):
            ends = points
            for _ in range(s):
                ends = {multiply_radical(p) for p in ends}
            assert len(points & ends) == counts[s]
    return q*(horizon+1)


if __name__ == "__main__":
    checked = sum(check(q,m) for q,m in [(2,4),(3,3),(4,2)])
    print(f"Checked {checked} incomplete and complete ordinary run counts.")
