"""Certify a signed binary interior for the squared three-expanding-root unit."""
from math import lcm

import numpy as np
from scipy.spatial import cKDTree
from sympy import I, Poly, Rational, symbols


DEPTH = 15
SCALE = 10**6
CELLS = (384, 32, 32)
HALF_WIDTH = 2


def expanding_powers():
    """Round each component of the j-th expanding matrix with error < 1/SCALE."""
    x = symbols("x")
    half = [1, 1, 1, 0, -1, -1, -1, 0, 0, 1]
    polynomial = Poly.from_list(half + half[-2::-1], x)
    real = Rational("-1.1442985419724163")
    nonreal = Rational("-0.2590239024594184") + I * Rational("0.9992890388189678")
    radius = Rational(1, 10**13)
    assert polynomial.count_roots(real - radius, real + radius) == 1
    diagonal = (1 + I) * radius
    assert polynomial.count_roots(nonreal - diagonal, nonreal + diagonal) == 1
    # Each true root and the rational point paired to it have modulus <= 6/5.
    limit = Rational(6, 5)
    assert abs(real) + 2 * radius < limit
    r, y = nonreal.as_real_imag()
    assert r**2 + y**2 < (limit - 2 * radius)**2
    exponent = 2 * DEPTH
    assert exponent * limit**(exponent - 1) * 2 * radius < Rational(1, 2 * SCALE)
    powers = []
    for j in range(1, DEPTH + 1):
        real_part, imaginary_part = (nonreal**(2*j)).as_real_imag()
        coords = (real**(2*j), real_part, imaginary_part)
        powers.append([int(round(SCALE * t)) for t in coords])
    return np.array(powers, dtype=np.int64)


def certify_cover():
    powers = expanding_powers()
    tags = np.zeros((1, 3), dtype=np.int64)
    for row in powers:
        tags = np.concatenate((tags + row, tags - row))
    # Every row represents one sign word. The floating-point tree only selects a
    # candidate. Signed 64-bit integers verify the image of the entire cell.
    tree = cKDTree(tags)
    n_real, n_y, n_z = CELLS
    assert n_y == n_z
    grid = lcm(*CELLS)
    assert grid == 384 and np.max(np.abs(powers)) < 300*SCALE
    assert np.max(np.abs(tags)) < 300*SCALE
    # After multiplying by SCALE*grid, all intermediate values are below 10^13.
    def centers(n):
        return HALF_WIDTH * (2*np.arange(n, dtype=np.int64) + 1 - n) * (grid//n)

    real_power, a, b = powers[-1]
    complex_y, complex_z = np.meshgrid(centers(n_y), centers(n_z), indexing="ij")
    target_y = (a*complex_y - b*complex_z).ravel()
    target_z = (b*complex_y + a*complex_z).ravel()

    # In scaled units each center's discrepancy from matrix and sign rounding
    # is <= half_width + depth (real), or <= 2*half_width + depth (nonreal).
    # The other summand encloses the whole cell via the exact matrix-row bound.
    real_margin = (HALF_WIDTH + DEPTH)*grid + (abs(real_power) + 1)*HALF_WIDTH*(grid//n_real)
    complex_margin = ((2*HALF_WIDTH + DEPTH)*grid
                      + (abs(a) + abs(b) + 2)*HALF_WIDTH*(grid//n_y))
    margin = np.array([real_margin, complex_margin, complex_margin], dtype=np.int64)
    box_limit = HALF_WIDTH*SCALE*grid
    largest = 0
    for center in centers(n_real):
        target = np.column_stack((np.full(n_y*n_z, center*real_power,
                                          dtype=np.int64), target_y, target_z))
        nearest = tree.query(target/grid, p=np.inf)[1]
        bound = np.abs(target - grid*tags[nearest]) + margin
        largest = max(largest, int(bound.max()))
    assert largest < box_limit
    print(f"{n_real*n_y*n_z:,} cells, depth {DEPTH}, {len(tags):,} words; "
          f"all returned coordinates have absolute value <= {largest}/{SCALE*grid} < 2.")


if __name__ == "__main__":
    certify_cover()
