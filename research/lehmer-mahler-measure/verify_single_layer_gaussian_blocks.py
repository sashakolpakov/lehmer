"""Replay finite Fourier and Gaussian block identities for the one-layer bound."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import cos, exp, isclose, pi, sqrt

from verify_prime_period_cube_pairs import quadratic_period


def transpose(matrix):
    return tuple(zip(*matrix))


def multiply(left, right):
    return tuple(tuple(sum(x * y for x, y in zip(row, column))
                       for column in transpose(right)) for row in left)


def add(left, right, factor=1):
    return tuple(tuple(x + factor * y for x, y in zip(a, b))
                 for a, b in zip(left, right))


def scale(matrix, factor):
    return tuple(tuple(factor * x for x in row) for row in matrix)


def det(matrix):
    (a, b), (c, d) = matrix
    return a * d - b * c


def inverse(matrix):
    (a, b), (c, d) = matrix
    return scale(((d, -b), (-c, a)), Fraction(1, det(matrix)))


def psd(matrix):
    return (matrix[0][1] == matrix[1][0] and matrix[0][0] >= 0
            and matrix[1][1] >= 0 and det(matrix) >= 0)


def congruence(left, covariance):
    return multiply(multiply(left, covariance), transpose(left))


def rational_bases():
    # The orbit has eight different projective column directions before peeling.
    a = Fraction(4, 5)
    rotation = ((Fraction(3, 5), Fraction(-4, 5)),
                (Fraction(4, 5), Fraction(3, 5)))
    transition = scale(rotation, a)
    identity = ((1, 0), (0, 1))
    q = ((0, 0), (0, 0))
    power = identity
    columns = []
    for _ in range(8):
        column = tuple(row[:1] for row in power)
        columns.append(column)
        q = add(q, multiply(column, transpose(column)))
        power = multiply(transition, power)

    remaining = list(range(len(columns)))
    count = 3
    basis_matrices = []
    for _ in range(count):
        def pair_matrix(pair):
            return transpose(tuple(tuple(x[0] for x in columns[j]) for j in pair))

        pair = max(combinations(remaining, 2), key=lambda ij: abs(det(pair_matrix(ij))))
        basis = pair_matrix(pair)
        change = inverse(basis)
        for j in remaining:
            assert all(abs(x[0]) <= 1 for x in multiply(change, columns[j]))
        basis_matrices.append(basis)
        remaining = [j for j in remaining if j not in pair]
    inverse_covariances = [congruence(inverse(b), q) for b in basis_matrices]
    largest_trace = max(k[0][0] + k[1][1] for k in inverse_covariances)
    c = Fraction(count, 2) / largest_trace
    common = scale(q, c)
    # Rational stationary covariance for this choice of common block noise.
    outer = ((1, 0), (0, 0))
    r = Fraction(1)
    basis_symmetric = (outer, ((0, 1), (1, 0)), ((0, 0), (0, 1)))
    entries = ((0, 0), (0, 1), (1, 1))
    images = [add(x, congruence(transition, x), -1) for x in basis_symmetric]
    rows = [[r * image[i][j] for image in images] + [r * outer[i][j]] for i, j in entries]
    for i in range(3):
        pivot = rows[i][i]
        rows[i] = [value / pivot for value in rows[i]]
        for j in range(3):
            if j != i:
                rows[j] = [x - rows[j][i] * y for x, y in zip(rows[j], rows[i])]
    xx, xy, yy = (row[-1] for row in rows)
    sigma = scale(((xx, xy), (xy, yy)), c)
    assert add(sigma, congruence(power, sigma), -1) == common
    for b, raw in zip(basis_matrices, inverse_covariances):
        k = scale(raw, c)
        assert congruence(b, k) == common
        assert psd(add(scale(identity, Fraction(count, 2)), k, -1))
        conditional = add(k, congruence(multiply(k, transpose(b)), inverse(sigma)), -1)
        assert psd(add(conditional, k, -(det(power) ** 2)))
    return len(basis_matrices)


def gaussian_weight(variance, x):
    return exp(-x * x / (2 * variance)) / sqrt(2 * pi * variance)


def scalar_kernel(variance, theta):
    grid = range(-28, 29)
    return (sum(gaussian_weight(variance, k) * cos(k * theta) for k in grid)
            / sum(gaussian_weight(variance, k) for k in grid))


def density_replay():
    b = 0.72
    v = 1.35
    size = sqrt((1 - b*b) / v)
    grid = range(-28, 29)
    prior = sum(gaussian_weight(v, k) for k in grid)
    j = b*b*v
    majorant = 1 + 2 * sum(exp(-2*pi*pi*j*k*k) for k in range(1, 12))
    for index in range(-30, 31):
        y = index / 5
        ratio = sum(gaussian_weight(v, k) * gaussian_weight(b*b, y-size*k)
                    for k in grid) / prior / gaussian_weight(1, y)
        conditional = sum(gaussian_weight(j, k-v*size*y) for k in grid) / prior
        assert isclose(ratio, conditional, rel_tol=1e-12)
        assert ratio <= majorant + 1e-12
    return 61


def native_replay(p):
    _, order, sites = quadratic_period(p)
    a = (sqrt(5) - 1) / 2
    block = 3
    weights = [a**(2*j) for j in range(block)]
    total = sum(weights)
    weights = [w / total for w in weights]
    residue_counts = Counter(sum(sites[j] for j in range(p) if mask >> j & 1) % order
                             for mask in range(1 << p))
    collision = sum(v*v for v in residue_counts.values()) / 4**p
    fourier = 0
    bound = 0
    for h in range(order):
        angles = [2*pi*((h*g) % order)/order for g in sites]
        ordinary = 1
        comparison = 1
        for j in range(0, p - block + 1, block):
            product_value = 1
            for angle in angles[j:j+block]:
                product_value *= cos(angle/2)**2
            kernel = sum(w * scalar_kernel(1/(2*w), angle)
                         for w, angle in zip(weights, angles[j:j+block]))
            assert product_value <= kernel + 2e-13
            comparison *= kernel
            ordinary *= product_value
        for angle in angles[p-p%block:]:
            ordinary *= cos(angle/2)**2
        fourier += ordinary/order
        bound += comparison/order
    assert isclose(collision, fourier, rel_tol=2e-12)
    assert collision <= bound + 1e-13

    u = 2*(p//4)
    supports = list(combinations(range(p), u))
    conditional_probability = len(supports) / 2**p
    switch_bound = 0
    for h in range(order):
        value = 1
        for j in range(0, p-1, 2):
            angle = pi*h*(sites[j]-sites[j+1])/order
            value *= (1+abs(cos(angle)))/2
        switch_bound += value/order/conditional_probability
    for signs in product((-1, 1), repeat=u):
        counts = Counter(sum(sign*sites[j] for sign, j in zip(signs, support)) % order
                         for support in supports)
        assert max(counts.values())/len(supports) <= switch_bound + 1e-13
    return order, 2**u


def native_salem_period():
    # Ascending coefficients below the leading term of Lehmer's polynomial.
    coefficients = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)

    def shift(row):
        return tuple(x-c*row[-1] for x, c in zip((0,)+row[:-1], coefficients))

    powers = [(1,)+(0,)*9]
    for _ in range(30):
        powers.append(shift(powers[-1]))
    multiplication = [tuple(map(sum, zip(*powers)))]
    for _ in range(9):
        multiplication.append(shift(multiplication[-1]))
    assert not any(x % 2 for row in multiplication for x in row)
    # Prove Phi_31(alpha)/2 is a unit by its exact multiplication determinant.
    rows = [[Fraction(x, 2) for x in row] for row in multiplication]
    determinant = 1
    for j in range(len(rows)):
        i = next(k for k in range(j, len(rows)) if rows[k][j])
        if i != j:
            rows[i], rows[j] = rows[j], rows[i]
            determinant *= -1
        pivot = rows[j][j]
        determinant *= pivot
        for i in range(j+1, len(rows)):
            factor = rows[i][j]/pivot
            rows[i] = [x-factor*y for x, y in zip(rows[i], rows[j])]
    assert abs(determinant) == 1
    # The native quotient is therefore (Z/2)^10, with the indicated vectors.
    sites = [sum((x % 2) << j for j, x in enumerate(row)) for row in powers]
    counts = Counter({0: 1})
    for v in sites:
        counts.update({x ^ v: w for x, w in list(counts.items())})
    assert len(counts) == 1024 and set(counts.values()) == {2**21}
    return Fraction(sum(v*v for v in counts.values()), 4**31)


if __name__ == "__main__":
    print("Lehmer p=31 exact one-layer collision:", native_salem_period())
    print("Exact rational selected bases:", rational_bases())
    print("Conditional density comparisons:", density_replay())
    for period in (5, 7, 11):
        characters, words = native_replay(period)
        print(f"p={period}: {characters} characters and {words} prescribed sign words")
