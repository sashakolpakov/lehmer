"""Certify the first width allowing a repeated pair t, tau*t for Lehmer's Salem number."""

from fractions import Fraction
from itertools import chain
from math import lcm


# Coefficients in increasing order of the degree-ten Lehmer polynomial.
POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
# Positive index i denotes 1-tau**i, negative index -i denotes -tau*(1-tau**i).
SEPARATOR_SITES = (464, 679, 818, 1356, -121, -585, -724, -1141, -1188, -1417)
PAIR_SITES = (215, 464, 585, 632, 1403, -121, -464, -585, -1141, -1309, -1419)


def solve(matrix, rhs):
    """Solve a nonsingular square system exactly."""
    rows = [list(map(Fraction, (*row, value))) for row, value in zip(matrix, rhs)]
    for i in range(len(rows)):
        pivot = next(j for j in range(i, len(rows)) if rows[j][i])
        rows[i], rows[pivot] = rows[pivot], rows[i]
        divisor = rows[i][i]
        rows[i] = [value / divisor for value in rows[i]]
        for j, row in enumerate(rows):
            if i != j and row[i]:
                factor = row[i]
                rows[j] = [a - factor * b for a, b in zip(row, rows[i])]
    return [row[-1] for row in rows]


def main():
    degree = len(POLYNOMIAL) - 1
    powers = [(1,) + (0,) * (degree - 1)]
    for _ in range(1420):
        shifted = (0,) + powers[-1]
        top = shifted[-1]
        powers.append(tuple(a - top * b for a, b in zip(shifted[:-1], POLYNOMIAL)))

    def column(site):
        left, right = (0, site) if site > 0 else (1 - site, 1)
        return tuple(a - b for a, b in zip(powers[left], powers[right]))

    separator = solve([column(i) for i in SEPARATOR_SITES], [1] * degree)
    denominator = lcm(*(value.denominator for value in separator))
    coefficients = [int(denominator * value) for value in separator]
    indices = chain(range(1, 1419), range(-1418, 0))
    assert min(sum(a * b for a, b in zip(coefficients, column(i))) for i in indices) == denominator

    pair_columns = [column(i) for i in PAIR_SITES]
    # Normalize the final entry of the positive dependency to one.
    multiplicities = solve(zip(*pair_columns[:-1]), [-value for value in pair_columns[-1]])
    multiplicities.append(Fraction(1))
    denominator = lcm(*(value.denominator for value in multiplicities))
    counts = [int(denominator * value) for value in multiplicities]
    assert all(count > 0 for count in counts)
    assert all(sum(a * b for a, b in zip(row, counts)) == 0 for row in zip(*pair_columns))
    assert len(str(sum(counts))) == 95
    print("Strict separation through exponent 1418 and positive relation at exponent 1419 verified.")


if __name__ == "__main__":
    main()
