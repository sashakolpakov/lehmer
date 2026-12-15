# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Enclose the mixed-signature determinant bounds with Arb."""
from math import comb, factorial
from functools import cache

from flint import arb, ctx

from verify_confluent_logarithmic_degree_cutoff import OCTIC, height, majorants

ctx.prec = 180
MULTIPLICITIES = {1: 16, 5: 1, 7: 2, 11: 3, 13: 3, 17: 2, 19: 1, 23: 1}


@cache
def grid_log_volume(dimension, count):
    return sum(
        (arb(factorial(i)**2 * comb(dimension+i, 2*i+1)) / factorial(2*i)).log()
        for i in range(count)
    )


def signature_constants():
    # Poitou (19), truncated after an upper Taylor polynomial at y=1/4.
    coefficients = [arb(1)/5, -arb(9)/175, arb(2)/105]
    odd_sums = [(1-arb(2)**(-s))*arb(s).zeta() for s in (3, 5, 7)]
    alternating_sums = [(1-arb(2)**(1-s))*arb(s).zeta() for s in (2, 4, 6)]
    assert arb.const_euler()+(4*arb.pi()).log()-sum(
        a*l for a, l in zip(coefficients, odd_sums)
    ) > arb("2.93")
    assert 1-sum(a*l for a, l in zip(coefficients, alternating_sums)) > arb("0.865")
    assert 24*arb.pi()/5 < arb("15.08")


def lower_bound(d, complex_trace_pairs, h):
    q = d//2
    c = complex_trace_pairs
    delta = arb("2.93") + arb("0.865")*(q-2*c)/q - arb("15.08")/q
    baseline = height(majorants(MULTIPLICITIES), d, delta)
    dimension = d*sum(MULTIPLICITIES.values())
    exponent_sum = sum(j*m for j, m in MULTIPLICITIES.items())
    correction = arb(0)
    for j, m in MULTIPLICITIES.items():
        gram = grid_log_volume(dimension, m)
        radial = gram + m*m*(-(-2*j*h).expm1()).log()
        improvement = max(arb(0), radial)
        if c:
            pair_gain = 2*gram - grid_log_volume(dimension, 2*m)
            pair_gain -= 2*m*m*(2*(j*h/(2*c)).sinh()).log()
            improvement = max(improvement, c*pair_gain)
        correction += improvement
    return baseline + correction/(dimension*exponent_sum)


def main():
    signature_constants()
    h = (arb(21)/20).log()
    assert (arb(21)/20)**2 > 1+27*(OCTIC-1)/216
    for d in range(56, 65, 2):
        bounds = [lower_bound(d, c, h) for c in range(d//4+1)]
        assert min(bounds) > arb("0.0494") > h
        print(f"Degree {d}, minimum over {len(bounds)} signatures: {min(bounds)}")
    print("Every surviving degree has M > 21/20; the octic minimum is exact.")


if __name__ == "__main__":
    main()
