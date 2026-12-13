"""Certify the optimized two-group collision estimate with interval arithmetic."""

from pathlib import Path
import sys

from flint import arb, ctx, fmpz_poly

# Reuse the scalar transition enumeration and positive-vector certificate.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "2026-12-11"))
from verify_plastic_reversal_collisions import returning_graph, spectral_bracket


def theta(argument):
    cutoff = 14
    partial = 1 + 2 * sum((-argument * j**2).exp() for j in range(1, cutoff))
    first = 2 * (-argument * cutoff**2).exp()
    ratio = (-argument * (2*cutoff+1)).exp()
    return partial.union(partial + first/(1 - ratio))


def main():
    ctx.prec = 160
    base = arb(2).log()
    plastic_upper = arb("1.32471795724475")
    assert plastic_upper**3 - plastic_upper - 1 > 0
    isolated_lower = arb("1.32497826594")
    value = 4*isolated_lower**8 - 5*isolated_lower**6 - 2*isolated_lower**4
    assert value - 5*isolated_lower**2 + 4 < 0

    s = arb("0.49828")
    q = 1/(4*s) - arb(1)/2
    y = 2*q / (arb(1)/24 + ((arb(1)/24)**2 + q/60).sqrt())
    sixth_cost = q*y - y**2/48 - y**3/720
    quartic_cost = 12*q**2

    def estimate(measure, cost):
        denominator = theta(s*measure**4)
        scalar = ((theta(s)/denominator).log() - cost)/(2*base)
        rank = denominator.log()/base
        return scalar, rank

    coarse = arb("1.32497")
    quartic, _ = estimate(coarse, quartic_cost)
    sixth, _ = estimate(coarse, sixth_cost)
    assert quartic > arb("0.40360419")
    assert sixth > arb("0.40360427")
    optimized, rank = estimate(isolated_lower, sixth_cost)
    assert optimized > arb("0.40361289890")
    assert rank > arb("0.52095")
    assert optimized + rank/250 > plastic_upper.log()/base
    large, _ = estimate(arb("1.326967"), sixth_cost)
    assert large > plastic_upper.log()/base

    rows = returning_graph(fmpz_poly([-1, -1, 0, 1]))
    assert len(rows) == 179
    _, upper = spectral_bracket(rows, "3.01951905264", "3.01951905266")
    equality_rate = (4/upper).log()/base
    assert equality_rate > arb("0.40568122")

    print("Coarse cutoff, quartic and sixth-order costs:", quartic, sixth)
    print("Isolated cutoff, scalar and rank contributions:", optimized, rank)
    print("Plastic equality collision exponent bounded below by:", equality_rate)


if __name__ == "__main__":
    main()
