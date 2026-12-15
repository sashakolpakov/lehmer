"""Certify the periodized Gaussian comparison for three biased binary lanes."""

from fractions import Fraction as F
from math import comb, factorial


def divided_chebyshev(count):
    """Power coefficients of (1-T_k(x))/(1-x), including k=0."""
    polynomials = [[0], [1]]
    for k in range(1, count):
        new = [2] + [2 * a for a in polynomials[k]]
        for j, a in enumerate(polynomials[k - 1]):
            new[j] -= a
        polynomials.append(new)
    return polynomials


def bernstein_coefficients(coefficients):
    """Convert from powers of x to the Bernstein basis on [-1,1]."""
    degree = len(coefficients) - 1
    shifted = [
        2**j * sum(coefficients[i] * comb(i, j) * (-1)**(i-j)
                   for i in range(j, degree + 1))
        for j in range(degree + 1)
    ]
    return [
        sum(shifted[j] * F(comb(i, j), comb(degree, j)) for j in range(i + 1))
        for i in range(degree + 1)
    ]


def subdivide(coefficients):
    left, right = [], []
    row = coefficients
    while row:
        left.append(row[0])
        right.append(row[-1])
        row = [(a + b) / 2 for a, b in zip(row, row[1:])]
    return left, right[::-1]


def main():
    # q = exp(-1/(2 sigma^2)), where sigma^2 = 158/125.
    exponent = -F(125, 316)
    partial = sum(exponent**j / factorial(j) for j in range(16))
    q_low, q_high = F(673296406, 10**9), F(673296407, 10**9)
    assert q_low < partial < partial + exponent**16 / factorial(16) < q_high
    denominator = 1 + 2 * sum(q_low**(k*k) for k in range(1, 7))

    # Fourier coefficients of the third power of the binary collision kernel.
    bias = F(99, 250)
    side = (1 - bias**2) / 4
    binary = {0: F(1)}
    for _ in range(3):
        new = {}
        for k, value in binary.items():
            for shift, weight in ((-1, side), (0, 1 - 2*side), (1, side)):
                j = k + shift
                new[j] = new.get(j, 0) + weight * value
        binary = new

    # For k=9+j, k^2 <= 81*(1+j)^2 and q^(k^2) <= q^81*(q^19)^j.
    ratio = q_high**19
    assert 81 * (1 + ratio) / (1 - ratio)**3 < 200
    tail = 200 * q_high**81 / denominator
    coefficients = [-tail] + [F(0)] * 7
    for k, polynomial in enumerate(divided_chebyshev(8)[1:], 1):
        difference = binary.get(k, 0) - q_high**(k*k) / denominator
        for j, a in enumerate(polynomial):
            coefficients[j] += difference * a

    # On [-1,1], each divided Chebyshev polynomial lies between 0 and k^2.
    # Our lower polynomial must be positive on both sides of every subdivision.
    cells = [bernstein_coefficients(coefficients)]
    for _ in range(8):
        next_cells = []
        for cell in cells:
            if min(cell) <= 0:
                next_cells.extend(subdivide(cell))
        cells = next_cells
    assert not cells
    print("Three-lane comparison holds at half-bias 99/500 and variance 158/125.")


if __name__ == "__main__":
    main()
