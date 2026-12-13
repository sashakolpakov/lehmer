"""Certify a square in the inverse-square signed-digit attractor of a degree-18 unit."""
from fractions import Fraction

from sympy import I, Poly, Rational, symbols


ROOT_SCALE = 10**8
GRID_SCALE = 10**6
ROOT_REAL = 46971191
ROOT_IMAG = 68716958
LENGTH = 14


def check_root():
    t = symbols("t")
    half = [1, 1, 1, 0, 0, -1, 0, -1, 0, -1]
    p = Poly.from_list(half + half[-2::-1], t)
    assert p.is_irreducible
    even = p * Poly(p.as_expr().subs(t, -t), t)
    assert all(even.nth(i) == 0 for i in range(1, 2 * p.degree(), 2))
    squared = Poly.from_list([even.nth(2*i) for i in reversed(range(p.degree()+1))], t)
    assert squared.is_irreducible
    x, y = Rational(ROOT_REAL, ROOT_SCALE), Rational(ROOT_IMAG, ROOT_SCALE)
    err = Rational(1, ROOT_SCALE)
    assert squared.count_roots(x-err + I*(y-err), x+err + I*(y+err)) == 1
    assert (x-err)**2 + (y-err)**2 > Rational(83, 100)**2
    assert (x+err)**2 + (y+err)**2 < 1


def rounded_prefix_centers():
    x, y = Fraction(ROOT_REAL, ROOT_SCALE), Fraction(ROOT_IMAG, ROOT_SCALE)
    a, b = Fraction(1), Fraction(0)
    centers = [(0, 0)]
    for _ in range(LENGTH):
        dx, dy = round(a * GRID_SCALE), round(b * GRID_SCALE)
        centers = [(cx+sign*dx, cy+sign*dy) for cx, cy in centers for sign in (-1, 1)]
        a, b = a*x - b*y, a*y + b*x
    return centers


def check_square_cover():
    centers = rounded_prefix_centers()
    side = 5 * GRID_SCALE // 4
    mesh = GRID_SCALE // 100
    reach = 58 * GRID_SCALE // 1000
    for x in range(-side, side+1, mesh):
        intervals = sorted(y for cx, y in centers if abs(cx-x) <= reach)
        top = -side
        for y in intervals:
            if y-reach > top:
                break
            top = max(top, y+reach)
        assert top >= side, (x, top)

    # Each complex root error is < 2/ROOT_SCALE. Both bases have modulus < 1.
    # Telescoping the power difference pays at most 2*j/ROOT_SCALE at site j.
    center_error = Fraction(LENGTH, 2*GRID_SCALE) + Fraction(LENGTH*(LENGTH-1), ROOT_SCALE)
    coordinate_error = Fraction(reach + mesh//2, GRID_SCALE) + center_error
    # A Euclidean disk of radius (5/4)*|z|^L lies in the image of the square.
    assert 2 * coordinate_error**2 < (Fraction(5, 4)*Fraction(83, 100)**LENGTH)**2
    print(f"Covered {len(centers)}-center system on {2*side//mesh+1} full vertical segments.")
    print(f"Uniform coordinate error at most {coordinate_error} before the inverse block.")


if __name__ == "__main__":
    check_root()
    check_square_cover()
