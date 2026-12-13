"""Certify the radical middle-curvature bound for the degree-ten Salem number."""
from flint import arb, ctx, fmpz_poly


def gaussian_mass_bounds(variance, terms=24):
    inverse = 1 / (2 * variance)
    partial = 1 + 2 * sum((-inverse * j * j).exp() for j in range(1, terms + 1))
    first = terms + 1
    first_term = (-inverse * first * first).exp()
    ratio_bound = (-inverse * (2 * first + 1)).exp()
    return partial, partial + 2 * first_term / (1 - ratio_bound)


def main():
    ctx.prec = 160
    polynomial = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    tau, = [z.real for z, multiplicity in polynomial.complex_roots()
            if multiplicity == 1 and z.imag == 0 and z.real > 1]
    correlation = arb(1) / 250
    radius_cutoff = arb(9) / 10
    pi = arb.pi()
    margin = (-pi**2 / 4).exp() * (1 - (-(radius_cutoff**4) / 6).exp())
    assert margin > arb(1) / 128
    assert (1 - arb(1) / 128) / 2 - radius_cutoff**2 / 6 > arb(1) / 3

    stride = 3
    variance = (1 - correlation) * stride / 2
    numerator, _ = gaussian_mass_bounds(variance)
    _, denominator = gaussian_mass_bounds(variance / tau**(2 * stride))
    rate_lower = (numerator / denominator).log() / stride
    bias_upper = (tau.log() - rate_lower - (1 - correlation**2).log() / 2)
    bias_upper /= ((1 + correlation) / (1 - correlation)).log()
    curvature_upper = -4 / (arb(1) / 2 + bias_upper)
    assert bias_upper < arb("0.002218395")
    assert curvature_upper < arb("-7.96466247")
    print("Upper bound on limiting tie excess:", bias_upper)
    print("Upper bound on limiting normalized curvature:", curvature_upper)


if __name__ == "__main__":
    main()
