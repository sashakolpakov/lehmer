"""Exact spectral inequalities for the folded difference link of an interval."""

from fractions import Fraction
from math import lcm

from verify_binary_subset_sum_link_half_eigenspace import (
    positive_semidefinite_nullity,
    reflected_link,
)


def check_interval(m, prime):
    adjacency, degrees = reflected_link(range(m), prime)
    weights = [0] * prime
    totals = [0] * prime
    squared_integer_gradient = 0
    for a in range(m):
        for b in range(m):
            if a == b:
                continue
            difference = a - b
            residue = difference % prime
            weights[residue] += 1
            totals[residue] += difference
            squared_integer_gradient += difference * difference

    # In the stated range every nonzero residue occurs as a direction.
    assert all(weights[1:])
    mean = [Fraction(totals[i], weights[i]) for i in range(1, prime)]
    captured = sum(weight * a * a for weight, a in zip(weights[1:], mean))
    h = 2 * m - prime
    eta = Fraction(prime**2 * (h**2 - 1), m**2 * (m**2 - 1))
    assert 1 - captured / squared_integer_gradient == eta
    assert degrees == [2 * (m - 2) * weight for weight in weights[1:]]

    lower = Fraction(m, 3 * (m - 2)) * eta
    upper = Fraction(m, 2 * (m - 2)) * eta
    # Prove (1/2 - lower)D - Adj is PSD on the entire centered subspace.
    # Adding twice the stationary projection fixes the one constant mode.
    total = sum(degrees)
    cutoff = Fraction(1, 2) - lower
    multiplier = lcm(total, cutoff.denominator)
    matrix = []
    for i, di in enumerate(degrees):
        row = []
        for j, dj in enumerate(degrees):
            value = 2 * (multiplier // total) * di * dj - multiplier * adjacency[i][j]
            if i == j:
                value += int(multiplier * cutoff) * di
            row.append(value)
        matrix.append(row)
    positive_semidefinite_nullity(matrix)

    if not captured:
        mean[0], mean[-1] = Fraction(1), Fraction(-1)
    norm = sum(di * a * a for di, a in zip(degrees, mean))
    quadratic = sum(
        a * sum(w * b for w, b in zip(row, mean))
        for a, row in zip(mean, adjacency)
    )
    assert sum(di * a for di, a in zip(degrees, mean)) == 0
    excess = Fraction(1, 2) - quadratic / norm
    assert lower <= excess <= upper


def main():
    primes = (5, 7, 11, 13, 17, 19, 23, 29, 31)
    cases = [(m, p) for p in primes for m in range(max(4, p // 2 + 1), p + 1)]
    for m, prime in cases:
        check_interval(m, prime)
    print(f"Verified both spectral bounds and the exact slope loss on {len(cases)} interval links.")


if __name__ == "__main__":
    main()
