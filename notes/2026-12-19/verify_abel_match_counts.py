"""Exact small-field checks of the Abel resolvent and monotone coefficient bounds.

Run with Python 3 and the standard library. These finite checks do not certify
the uniform inequalities or their asymptotic constants.
"""

from fractions import Fraction


def solve(matrix, rhs):
    """Solve a strictly diagonally dominant rational system."""
    rows = [row + [value] for row, value in zip(matrix, rhs)]
    for j in range(len(rows)):
        pivot = rows[j][j]
        assert pivot
        rows[j] = [x / pivot for x in rows[j]]
        for i in range(len(rows)):
            if i == j or not rows[i][j]:
                continue
            scale = rows[i][j]
            rows[i] = [x - scale * y for x, y in zip(rows[i], rows[j])]
    return [row[-1] for row in rows]


def pair_counts(p, y, length):
    """Count all ordered subset pairs by their difference."""
    counts = [[1] + [0] * (p - 1)]
    for i in range(length):
        step = pow(y, i, p)
        row = counts[-1]
        counts.append([
            row[(x - step) % p] + 2 * row[x] + row[(x + step) % p]
            for x in range(p)
        ])
        assert sum(counts[-1]) == 4 ** (i + 1)
    return counts


def matches(p, y, counts):
    """Return the sum over cuts of L_s(a) for each displacement a."""
    n = p.bit_length()
    total = [0] * p
    for s in range(n + 1):
        before, after = pow(y, -1, p), pow(y, n - s, p)
        bins = [
            counts[s][x * before % p] * counts[n - s][-after * x % p]
            for x in range(p)
        ]
        for a in range(p):
            total[a] += sum(min(b, bins[(x + a) % p]) for x, b in enumerate(bins))
    return total


def resolvent(p, period, t, counts):
    """Discounted displacement law from a single period."""
    z = 1 - t
    matrix = [
        [
            int(x == y) - z ** period * Fraction(counts[period][(x - y) % p], 4 ** period)
            for y in range(p)
        ]
        for x in range(p)
    ]
    rhs = [
        t * sum(z ** k * Fraction(counts[k][x], 4 ** k) for k in range(period))
        for x in range(p)
    ]
    law = solve(matrix, rhs)
    assert min(law) >= 0 and sum(law) == 1
    return law


def main():
    systems = inequalities = 0
    for p in (3, 5, 7, 11, 13, 17, 19):
        for y in range(1, p):
            period = next(k for k in range(1, p) if pow(y, k, p) == 1)
            if period < p.bit_length():
                continue
            counts = pair_counts(p, y, 96)
            weights = matches(p, y, counts)
            coefficients = [
                Fraction(sum(a * b for a, b in zip(weights, row)), 4 ** m * weights[0])
                for m, row in enumerate(counts)
            ]
            assert coefficients[0] == 1
            assert all(a >= b for a, b in zip(coefficients, coefficients[1:]))
            for denominator in (2, 3, 5):
                t = Fraction(1, denominator)
                z = 1 - t
                law = resolvent(p, period, t, counts)
                value = sum(a * b for a, b in zip(law, weights)) / weights[0]
                partial = t * sum(z ** m * c for m, c in enumerate(coefficients))
                assert partial <= value <= partial + z ** len(coefficients) * coefficients[-1]
                systems += 1
                for m, c in enumerate(coefficients):
                    assert (value - 1 + z ** m) / z ** m <= c <= value / (1 - z ** (m + 1))
                    inequalities += 1
    print(f"Checked {systems} Abel resolvents and {inequalities} two-sided bounds.")


if __name__ == "__main__":
    main()
