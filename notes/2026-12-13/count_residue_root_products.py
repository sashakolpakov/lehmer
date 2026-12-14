# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.8"]
# ///
"""Count equal products among the geometric roots of a polynomial modulo a prime.

Run `uv run count_residue_root_products.py 2 -1 -1 1` to reduce X²-X-1
at 2. Supply the prime first, then all integer coefficients in ascending
degree. The polynomial must be monic with constant coefficient ±1.

All roots in the algebraic closure of the residue field count once, including
roots repeated in the reduction. Each ordered pair may use the same root
twice. The denominator is the cube of the original polynomial degree.
"""

import argparse
from fractions import Fraction

from flint import fmpz, fmpz_mod_mpoly_ctx, fmpz_mod_poly_ctx


def product_multiplicities(prime, coefficients):
    """Return (residue root count, {pair multiplicity: product count})."""
    ring = fmpz_mod_poly_ctx(prime)
    reduced = ring(coefficients)
    roots = ring.one()
    for factor, _ in reduced.factor_squarefree()[1]:
        roots *= factor

    # At each nonzero root u of roots(X), X^r roots(Y/X) evaluates
    # to the monic polynomial whose roots are all products u*v.
    r = roots.degree()
    terms = [(j, int(c)) for j, c in enumerate(roots.coeffs()) if c]
    plane = fmpz_mod_mpoly_ctx.get(("x", "y"), prime)
    first = plane.from_dict({(j, 0): c for j, c in terms})
    second = plane.from_dict({(r - j, j): c for j, c in terms})
    resultant = first.resultant(second, "x")
    values = [0] * (r * r + 1)
    for (_, power), coefficient in resultant.terms():
        values[power] = int(coefficient)
    product_polynomial = ring(values)
    counts = {}
    for factor, multiplicity in product_polynomial.factor_squarefree()[1]:
        counts[multiplicity] = counts.get(multiplicity, 0) + factor.degree()
    return r, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prime", type=int)
    parser.add_argument("coefficients", nargs="+", type=int, metavar="coefficient")
    args = parser.parse_args()
    if args.prime < 2 or not fmpz(args.prime).is_prime():
        parser.error("expected a prime residue characteristic")
    coefficients = args.coefficients
    if len(coefficients) < 2 or coefficients[-1] != 1 or abs(coefficients[0]) != 1:
        parser.error("expected a nonconstant monic polynomial with constant coefficient ±1")
    degree = len(coefficients) - 1
    roots, counts = product_multiplicities(args.prime, coefficients)
    energy = sum(m * m * count for m, count in counts.items())
    print(f"degree = {degree}")
    print(f"distinct geometric roots = {roots}")
    print(f"distinct pair products = {sum(counts.values())}")
    print(f"equal-product ordered quadruples = {energy}")
    print(f"energy / degree^3 = {Fraction(energy, degree**3)}")


if __name__ == "__main__":
    main()
