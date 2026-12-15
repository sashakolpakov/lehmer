# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Certify M > 1.0605 in stable degree 56 with finitely many weighted Gram matrices."""

from functools import cache
from math import comb

from flint import arb, arb_mat, ctx

from verify_degree_56_paired_discriminant import (
    CELLS, DEGREE, DIMENSION, KNOTS, POWER_SUM, PROFILE, grid_log_volume,
    height, log_discriminant, majorants,
)


def row_weights():
    points = [arb(2*l+1-DIMENSION)/DIMENSION for l in range(DIMENSION)]
    logs = [-5*y**2-5*y**8-20*y**32 for y in points]
    average = sum(logs)/DIMENSION
    return [(z-average).exp() for z in logs]


def weighted_grams(weights, h):
    @cache
    def block(m, step):
        ratio = (h*step/CELLS).exp()
        moments = [arb(0) for _ in range(2*m-1)]
        power = arb(1)
        for row, weight in enumerate(weights):
            term = weight*power
            for i in range(min(row+1, len(moments))):
                moments[i] += comb(row, i)*term
            power *= ratio
        return [
            [sum(comb(k, i)*comb(i, i+j-k)*moments[k]
                 for k in range(max(i, j), i+j+1)) for i in range(m)]
            for j in range(m)
        ]

    @cache
    def log_gram(groups):
        # node moduli are exp(h*step/CELLS); column scalars cancel on symmetric groups
        columns = [(step, m, i) for step, m in groups for i in range(m)]
        matrix = arb_mat(len(columns), len(columns))
        for row, (s, a, i) in enumerate(columns):
            for col, (t, b, j) in enumerate(columns):
                matrix[row, col] = block(max(a, b), s+t)[i][j]
        determinant = matrix.det()
        assert determinant > 0
        return determinant.log()

    return log_gram


def slope_cells(log_gram, max_weight, j, m, h):
    ell = log_gram(((0, m),))
    ordinates = [log_gram(((0, 2*m),))]
    for t in KNOTS[1:]:
        radius = j*h*t/CELLS
        gram = log_gram(((-j*t, m), (j*t, m)))
        ordinates.append(gram - 2*m*m*(2*radius.sinh()).log())
    for segment, (x, y) in enumerate(zip(KNOTS, KNOTS[1:])):
        for i in range(x, y):
            left, right = j*h*i/CELLS, j*h*(i+1)/CELLS
            chord = (ordinates[segment]*(y-i)+ordinates[segment+1]*(i-x))/(y-x)
            angular = 2*m*DIMENSION*left + 2*ell - chord - 2*m*m*(2*right.sinh()).log()
            radial = 2*m*m*left
            if i:
                inner = ell-m*max_weight+m*m*(-(-2*left).expm1()).log()
                radial += 2*max(arb(0), inner)
            yield max(angular, radial)


def main():
    ctx.prec = 3200
    h = (arb(2121)/2000).log()
    weights = row_weights()
    gram = weighted_grams(weights, h)
    ordinary = sum(grid_log_volume(DIMENSION, m) for m in PROFILE.values())
    weighted = sum(gram(((0, m),)) for m in PROFILE.values())
    scale = 2*DIMENSION*POWER_SUM
    profile = majorants(PROFILE)
    max_weight = max(weights).log()
    savings = [sum(row) for row in zip(*(
        slope_cells(gram, max_weight, j, m, h) for j, m in PROFILE.items()
    ))]

    # With one expanding root all positive powers used here have the same angle.
    pairs = [(sign*j*CELLS, m) for j, m in PROFILE.items() if j > 1
             for sign in (-1, 1)]
    log_real = gram(tuple(pairs)) + gram(((-CELLS, PROFILE[1]), (CELLS, PROFILE[1])))
    ctx.prec = 140
    bases = [height(profile, DEGREE, log_discriminant(c)) for c in range(DEGREE//4+1)]
    real_bound = h + bases[0] + (DEGREE*ordinary-(DEGREE-2)*weighted-log_real)/scale
    assert real_bound.exp() > arb("1.06069")
    print(f"One expanding root: {real_bound.exp()}")

    correction = DEGREE*(ordinary-weighted)/scale
    worst = arb(1)
    for k in range(2, DEGREE//2+1):
        tilt = arb(1)/25 if k <= 4 else arb(0)
        for c in range(k//2+1):
            for i, saving in enumerate(savings):
                rhs = bases[c] + correction + tilt*h
                rhs += k*(saving/scale - tilt*h*(i+1)/CELLS)
                assert rhs > h, (k, c, i, rhs)
                worst = min(worst, rhs)
    assert worst.exp() > arb("1.06057")
    print(f"At least two expanding roots: {worst.exp()}")


if __name__ == "__main__":
    main()
