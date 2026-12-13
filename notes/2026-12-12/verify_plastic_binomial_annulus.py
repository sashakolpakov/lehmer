"""Certify that the plastic cubic passes the one-in-five annulus test."""

from flint import arb, ctx


def main():
    ctx.prec = 120
    lower = arb("1.324717957244745")
    upper = arb("1.324717957244747")
    assert lower**3 - lower - 1 < 0 < upper**3 - upper - 1
    root = lower.union(upper)
    real = -root / 2
    modulus_squared = 1 / root
    imag_squared = modulus_squared - real**2

    # The stable plane Gram eigenvalues are (a +/- |c|)/2.
    a = 1 / (1 - modulus_squared)
    abs_c = 1 / ((1 - (real**2 - imag_squared))**2 + 4 * real**2 * imag_squared).sqrt()
    ratio = (a + abs_c) / (a - abs_c)
    trace = 2 * (1 + real)**2 + imag_squared * (ratio + 1 / ratio)
    det = ((1 + real)**2 + imag_squared)**2
    spread = (trace**2 - 4 * det).sqrt()
    small, large = (trace - spread) / 2, (trace + spread) / 2
    axial = (1 + root)**2
    assert 0 < small < large < axial

    # The absolute axial coordinate is uniform in [0,1], independently
    # of azimuth, which folds by symmetry to the first quadrant.
    angle_bins, height_bins = 16, 256
    inner = 1 / (2 * arb(2).sqrt())
    total = arb(0)
    for j in range(angle_bins):
        theta = arb.pi() * arb(j).union(arb(j + 1)) / (2 * angle_bins)
        transverse = small + (large - small) * theta.cos()**2
        for i in range(height_bins):
            height = arb(i).union(arb(i + 1)) / height_bins
            squared = transverse + (axial - transverse) * height**2
            factor = 1 / (squared * squared.sqrt())
            overlap = (factor.min(arb(1)) - (inner * factor).max(inner)).max(arb(0))
            total += (overlap / (1 - inner)).lower()

    lower_bound = total / (angle_bins * height_bins)
    assert lower_bound > arb(1) / 5
    print('Certified plastic-cubic annular retention lower bound:', lower_bound)


if __name__ == '__main__':
    main()
