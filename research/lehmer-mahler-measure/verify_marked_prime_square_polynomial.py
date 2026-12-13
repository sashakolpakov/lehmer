#!/usr/bin/env python3
"""Replay polynomial certificates on every lift of the marked residue."""

from fractions import Fraction
from itertools import combinations_with_replacement

from verify_binary_subset_sum_link_half_eigenspace import quinary_rows, saturated_kernel


def value_jet(polynomial, z, prime):
    """Return the value modulo p² and first derivative modulo p."""
    value = derivative = 0
    for coefficient in reversed(polynomial):
        derivative = (z * derivative + value) % prime
        value = (z * value + coefficient) % (prime * prime)
    return value, derivative


def evaluate(polynomial, point, modulus):
    return sum(c * pow(point, i, modulus) for i, c in enumerate(polynomial)) % modulus


def multiply(left, right):
    output = [0] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            output[i + j] += a * b
    return tuple(output)


def basis_coordinates(columns, targets=()):
    """Keep original pivot columns and express every target in that basis."""
    matrix = [list(map(Fraction, row)) for row in zip(*columns, *targets)]
    chosen = []
    for j, column in enumerate(columns):
        i = len(chosen)
        pivot = next((k for k in range(i, len(matrix)) if matrix[k][j]), None)
        if pivot is None:
            continue
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        diagonal = matrix[i][j]
        matrix[i] = [entry / diagonal for entry in matrix[i]]
        for k, row in enumerate(matrix):
            if k != i and row[j]:
                matrix[k] = [a - row[j] * b for a, b in zip(row, matrix[i])]
        chosen.append(column)
        if len(chosen) == len(matrix):
            break
    coords = []
    for j, target in enumerate(targets, start=len(columns)):
        coeffs = tuple(matrix[i][j] for i in range(len(chosen)))
        assert all(sum(a * u[k] for a, u in zip(coeffs, chosen)) == t
                   for k, t in enumerate(target)), "target outside rational span"
        coords.append(coeffs)
    return chosen, coords


def round_residual(target, basis, coordinates):
    nearest = [round(c) for c in coordinates]
    result = tuple(t - sum(a * u[k] for a, u in zip(nearest, basis))
                   for k, t in enumerate(target))
    for k, coefficient in enumerate(result):
        assert 2 * abs(coefficient) <= sum(abs(u[k]) for u in basis)
    return result


def check_fiber(polynomial, p, z, constant, slope):
    assert value_jet(polynomial, z, p) == (constant, slope)
    for k in range(p):
        expected = (constant + p * k * slope) % (p * p)
        assert evaluate(polynomial, z + p * k, p * p) == expected


def check_instance(p, x, n, *, prescribed_rank, all_jets=False, rows=None):
    powers = [pow(x, j, p) for j in range(n)]
    if rows is None:
        rows = quinary_rows(p, powers)
    assert all(len(row) == n and max(map(abs, row)) <= 2
               and evaluate(row, x, p) == 0 for row in rows)
    linear_basis, _ = basis_coordinates(rows)
    assert len(linear_basis) == prescribed_rank
    perpendicular = saturated_kernel(linear_basis, n)
    saturation = saturated_kernel(perpendicular, n)
    witness = next(t for t in saturation if evaluate(t, x, p))
    assert len(saturation) == prescribed_rank
    square = multiply(witness, witness)
    square_value, square_slope = value_jet(square, x, p)

    products = [multiply(u, v) for u, v in combinations_with_replacement(linear_basis, 2)]
    assert all(value_jet(row, x, p) == (0, 0) for row in products)
    basis, (square_coords,) = basis_coordinates(products, [square])
    for b in range(p):
        scale = p * ((b * pow(square_value, -1, p)) % p)
        h = round_residual([scale * t for t in square], basis,
                           [scale * t for t in square_coords])
        assert len(h) == 2 * n - 1 and max(map(abs, h)) <= 2 * n * len(basis)
        check_fiber(h, p, x, p * b, 0)

    # The products and their one-step shifts have zero value and derivative
    # in the jet ring. Their span contains both T² and X T².
    padded = [(*u, 0) for u in products] + [(0, *u) for u in products]
    targets = [(*square, 0), (0, *square)]
    basis, (constant_coords, linear_coords) = basis_coordinates(padded, targets)
    if all_jets:
        jets = ((c, d) for c in range(p * p) for d in range(p))
    else:
        jets = [(0, 1), (1, 0), (p - 1, 1), (p + 1, p - 1), (p * p - 1, p - 1)]
    count = 0
    for constant, slope in jets:
        u = constant * pow(square_value, -1, p * p) % (p * p)
        b = (slope - u * square_slope) * pow(square_value, -1, p) % p
        a = (u - b * x) % (p * p)
        h = round_residual([a * v + b * w for v, w in zip(*targets)], basis,
                           [a * v + b * w for v, w in zip(constant_coords, linear_coords)])
        assert len(h) == 2 * n and max(map(abs, h)) <= 2 * n * len(basis)
        check_fiber(h, p, x, constant, slope)
        count += 1
    return count


def main():
    total = check_instance(5, 2, 2, prescribed_rank=2, all_jets=True)
    total += check_instance(7, 2, 3, prescribed_rank=3, all_jets=True)
    total += check_instance(83, 8, 4, prescribed_rank=4)
    total += check_instance(163, 3, 6, prescribed_rank=6)

    # Two genuine return rows already obstruct this mark in a proper
    # rational subspace. These two rows are a subsystem of the full returns.
    t = (1, 0, -1)
    subsystem = [multiply(t, u) for u in ((-2, 1), (1, 2))]
    assert tuple((u + 2 * v) // 5 for u, v in zip(*subsystem)) == (0, *t)
    total += check_instance(5, 2, 4, prescribed_rank=2, rows=subsystem, all_jets=True)

    p, x = 283, 93
    f = (-1, -1, 0, 0, 1)
    assert len({pow(x, j, p) for j in range(p - 1)}) == 141
    assert value_jet(f, x, p) == (7 * p, 0)
    check_fiber(tuple(81 * a for a in f), p, x, p, 0)
    print(f"{total} value-and-derivative targets and every scalar p-multiple verified "
          "on their full fibers; all 283 lifts of 93 passed the quartic check.")


if __name__ == "__main__":
    main()
