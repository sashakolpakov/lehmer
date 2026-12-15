"""Exact comparisons in the width-8192 bound for binary sums at Lehmer's number."""

from fractions import Fraction
from math import factorial


def determinant(matrix):
    """Bareiss elimination on a positive definite integer matrix."""
    rows = [row.copy() for row in matrix]
    previous = 1
    for k in range(len(rows) - 1):
        pivot = rows[k][k]
        assert pivot > 0
        for i in range(k + 1, len(rows)):
            for j in range(k + 1, len(rows)):
                value = pivot * rows[i][j] - rows[i][k] * rows[k][j]
                quotient, remainder = divmod(value, previous)
                assert remainder == 0
                rows[i][j] = quotient
        previous = pivot
    return rows[-1][-1]


def gram_determinants(polynomial, indices):
    """Return Delta_k via the 10-by-10 Gram matrix of the first k+10 powers."""
    degree = len(polynomial) - 1
    vector = [1] + [0] * (degree - 1)
    matrix = [[0] * degree for _ in range(degree)]
    result = {}
    for width in range(1, degree + max(indices) + 1):
        for i in range(degree):
            for j in range(i + 1):
                matrix[i][j] += vector[i] * vector[j]
                matrix[j][i] = matrix[i][j]
        if width - degree in indices:
            result[width - degree] = determinant(matrix)
        overflow = vector[-1]
        vector = [0] + vector[:-1]
        for i in range(degree):
            vector[i] -= overflow * polynomial[i]
    return result


def main():
    # Coefficients in ascending order. P(T^2) = L(T)L(-T).
    lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    polynomial = [1, -1, 0, -1, 1, -1, 1, -1, 0, -1, 1]
    product = [0] * 21
    for i, a in enumerate(lehmer):
        for j, b in enumerate(lehmer):
            product[i + j] += a * b * (-1) ** j
    assert product[::2] == polynomial and product[1::2] == [0] * 10

    width = 8192
    relation_rank = width // 2 - 10
    starts = [1, 2, 8, 32, 128]
    bounds = [Fraction(9), Fraction(5), Fraction(25, 8),
              Fraction(7, 3), Fraction(41, 20)]
    exponentials = [7, 36, 300, 2100, 6000]
    indices = {relation_rank, *starts, *(j - 1 for j in starts)}
    gram = gram_determinants(polynomial, indices)
    loss = Fraction(0)
    for j, end, bound, lower in zip(
            starts, starts[1:] + [relation_rank + 1], bounds, exponentials):
        assert gram[j] <= bound * gram[j - 1]
        argument = 18 / bound
        assert sum(argument**k / factorial(k) for k in range(36)) > lower
        loss += Fraction(2 * (end - j), lower - 1)
    assert loss < 3
    assert 6**10 * gram[relation_rank] * 50**(2 * width) > (
        36 * 3**6 * 59**(2 * width)
    )
    print(f"Poisson correction < {loss} < 3")
    print("K_8192(tau) > 6 * (59/50)^8192")


if __name__ == "__main__":
    main()
