# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Certify the degree-56 measure bound with a single confluent profile."""

from math import comb
from pathlib import Path
import sys

from flint import arb, arb_mat, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-14"))
from verify_mixed_signature_octic_minimum import grid_log_volume, height, majorants

DEGREE = 56
PROFILE = {1: 19, 5: 2, 7: 3, 11: 4, 13: 3, 17: 2, 19: 1}
DIMENSION = DEGREE * sum(PROFILE.values())
POWER_SUM = sum(j*m for j, m in PROFILE.items())
CELLS = 1024
KNOTS = (0, 32, 64, 128, 256, 512, 1024)


def log_discriminant(complex_pairs):
    q = DEGREE // 2
    rho = arb(q - 2*complex_pairs) / q
    y = arb(7) / 25
    loss = arb(0)
    for k in range(1, 14):
        numerator = (-1)**(k+1) * 9 * 2**(2*k+4) * y**k
        denominator = (2*k+1)*(2*k+3)*(2*k+4)*(2*k+6)
        odd = (1-arb(2)**(-2*k-1))*arb(2*k+1).zeta()
        alternating = (1-arb(2)**(1-2*k))*arb(2*k).zeta()
        loss += numerator * (odd + rho*alternating) / denominator
    return arb.const_euler()+(4*arb.pi()).log()+rho-12*arb.pi()/(5*q*y.sqrt())-loss


def moment_block(m, u):
    """Return sum_l binom(l,i) binom(l,j) u^l, with DIMENSION rows."""
    moments = [arb(0) for _ in range(2*m-1)]
    weight = arb(1)
    for row in range(DIMENSION):
        for i in range(min(row+1, len(moments))):
            moments[i] += comb(row, i)*weight
        weight *= u
    return [
        [sum(comb(k, i)*comb(i, i+j-k)*moments[k]
             for k in range(max(i, j), i+j+1)) for i in range(m)]
        for j in range(m)
    ]


def log_schur_factor(m, radius, middle):
    blocks = [moment_block(m, (-2*radius).exp()), middle,
              moment_block(m, (2*radius).exp())]
    gram = arb_mat(2*m, 2*m)
    for i in range(2*m):
        for j in range(2*m):
            gram[i, j] = blocks[i//m + j//m][i % m][j % m]
    determinant = gram.det()
    assert determinant > 0
    return determinant.log() - 2*m*m*(2*radius.sinh()).log()


def cell_savings(h):
    m = PROFILE[1]
    middle = moment_block(m, arb(1))
    values = [grid_log_volume(DIMENSION, 2*m)] + [
        log_schur_factor(m, h*t/CELLS, middle) for t in KNOTS[1:]
    ]
    costs = [arb(0) for _ in range(CELLS)]
    for power, multiplicity in PROFILE.items():
        m = multiplicity
        ell = grid_log_volume(DIMENSION, m)
        ell2 = grid_log_volume(DIMENSION, 2*m)
        segment = 0
        for i in range(CELLS):
            left = h*power*i/CELLS
            right = h*power*(i+1)/CELLS
            if power == 1:
                if i == KNOTS[segment+1]:
                    segment += 1
                x, y = KNOTS[segment:segment+2]
                chord = (values[segment]*(y-i) + values[segment+1]*(i-x))/(y-x)
            else:
                chord = ell2 + 2*m*(DIMENSION-2*m)*left
            angular = 2*m*DIMENSION*left + 2*ell - chord - 2*m*m*(2*right.sinh()).log()
            radial = 2*m*m*left
            if i:
                infinite_gain = ell + m*m*(-(-2*left).expm1()).log()
                radial += 2*max(arb(0), infinite_gain)
            costs[i] += max(angular, radial)
    return costs


def main():
    ctx.prec = 2200
    h = (arb(105721)/100000).log()
    savings = cell_savings(h)
    ctx.prec = 140
    scale = 2*DIMENSION*POWER_SUM
    profile = majorants(PROFILE)
    # Every compatible signature is checked. Positive tilts use the right endpoint.
    tilt_per_thousand = {1: 75, 2: 30, 3: 25, 4: 18}
    worst = arb(1)
    for k in range(1, DEGREE//2+1):
        tilt = arb(tilt_per_thousand.get(k, 0))/1000
        for c in range(k//2+1):
            base = height(profile, DEGREE, log_discriminant(c))
            for i, saving in enumerate(savings):
                rhs = base + tilt*h + k*(saving/scale - tilt*h*(i+1)/CELLS)
                assert rhs > h, (k, c, i, rhs)
                worst = min(worst, rhs)
    print(f"All signatures force M > 1.05721. Least right side after exponentiating: {worst.exp()}")


if __name__ == "__main__":
    main()
