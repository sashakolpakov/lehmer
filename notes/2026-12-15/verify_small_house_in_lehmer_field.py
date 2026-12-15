# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Certify all elements of house at most 7/5 in the field of Lehmer's Salem number."""

from itertools import product
from math import prod

from flint import acb_poly, arb, ctx, fmpz, fmpz_poly


def main():
    ctx.prec = 128
    p = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    assert p.factor() == (1, [(p, 1)])
    assert p.resultant(p.derivative()) == -(36497**2) and fmpz(36497).is_prime()
    roots = p.complex_roots()
    assert len(roots) == 10 and all(m == 1 for _, m in roots)
    radius = arb(7)/5
    derivative = acb_poly(p.derivative())
    coefficient_bounds = [arb(0) for _ in range(10)]
    for root, _ in roots:
        # Descending coefficients of P(X)/(X-root) by synthetic division.
        quotient = [1]
        for k in range(9, 0, -1):
            quotient.append(root*quotient[-1] + p[k])
        weight = radius * abs(root**4 / derivative(root))
        for j, value in enumerate(reversed(quotient)):
            coefficient_bounds[j] += weight*abs(value)
    bounds = [int(v.floor().unique_fmpz()) for v in coefficient_bounds]
    assert bounds == [2] + [1]*8 + [2]

    # Evaluate the rational-coefficient numerator at the two real places and
    # one root in each complex-conjugate pair.
    places = [(r, radius*abs(r)**4) for r, _ in roots if r.imag >= 0]
    assert len(places) == 6
    expected = {(0,)*10}
    for j in range(2, 7):
        for sign in (-1, 1):
            expected.add(tuple(sign if i == j else 0 for i in range(10)))
    survivors = set()
    for vector in product(*(range(-b, b+1) for b in bounds)):
        candidate = acb_poly(list(vector))
        if any(abs(candidate(r)) > bound for r, bound in places):
            continue
        assert all(abs(candidate(r)) < bound for r, bound in places)
        survivors.add(vector)
    assert survivors == expected
    print(f"{prod(2*b+1 for b in bounds)} integer vectors checked; {len(survivors)} survive.")
    print("The survivors are zero and the signed powers with exponents -2 through 2.")


if __name__ == "__main__":
    main()
