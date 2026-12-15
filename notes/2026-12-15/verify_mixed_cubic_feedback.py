"""Check the cubic feedback filters for one real and two nonreal roots."""

from fractions import Fraction
from itertools import product


# Endpoints are sixteenths of the cosine of the nonreal root's angle.
# Each tuple gives the upper endpoint, denominator, and nonconstant
# numerators of the multiplier R. Its constant term is one throughout.
TEMPLATES = (
    (-15, 100, (-73, 73, -42, 36)),
    (-14, 100, (-62, 61)),
    (-12, 100, (-57, 85)),
    (-10, 100, (-24, 37)),
    (-8, 100, (-6, 14)),
    (-4, 100, (21, -11, 8, 24)),
    (0, 100, (74,)),
    (4, 100, (111, 31)),
    (8, 100, (136, 73)),
    (10, 100, (166, 143, 65)),
    (12, 100, (181, 192, 136, 56)),
    (14, 1000, (1904, 2330, 2171, 1608, 914, 309)),
    (15, 100, (185, 241, 260, 240, 192, 133, 75, 28)),
    (16, 1000, (1827, 2453, 2841, 2950, 2766, 2325, 1822, 1360,
                949, 597, 314, 110)),
)


def product_tail_norm(cubic, multiplier):
    coefficients = [Fraction(0)] * (len(cubic) + len(multiplier) - 1)
    for i, left in enumerate(cubic):
        for j, right in enumerate(multiplier):
            coefficients[i + j] += left * right
    assert coefficients[0] == 1
    return sum(abs(value) for value in coefficients[1:])


def verify():
    real_bounds = (Fraction(1175, 1000), Fraction(1177, 1000))
    radius_max = Fraction(1001, 1000)
    square_bounds = (1, radius_max**2)
    left = Fraction(-1)
    worst = Fraction(0)
    for right_numerator, denominator, tail in TEMPLATES:
        right = Fraction(right_numerator, 16)
        assert left < right
        # Independent enclosures for g=2r cos(theta) and w=r^2.
        trace_bounds = (2 * min(left, radius_max * left),
                        2 * max(right, radius_max * right))
        multiplier = [1, *(Fraction(value, denominator) for value in tail)]
        for u, g, w in product(real_bounds, trace_bounds, square_bounds):
            cubic = (1, -u-g, w+u*g, -u*w)
            worst = max(worst, product_tail_norm(cubic, multiplier))
        left = right
    assert left == 1
    # For fixed R, every coefficient is separately affine in u,g,w.
    # Its absolute value is separately convex, so vertices suffice.
    assert worst < Fraction(1979, 1000)
    print(f"{len(TEMPLATES)} intervals, {8 * len(TEMPLATES)} vertices")
    print(f"Largest nonconstant coefficient norm: {worst}")


if __name__ == "__main__":
    verify()
