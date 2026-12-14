"""Rational certificate for the four-color phase majorant and its two margins."""

from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import factorial

GRID = 8192
SCALE = 10**8
EXP_GRID = 2048
PARAMETER = Fraction(129, 5)
PI_LO = Fraction(333, 106)
PI_HI = Fraction(355, 113)


@cache
def sine_squared_lower(distance):
    """Return a scaled lower bound for sin(pi*distance/GRID)^2."""
    t = PI_LO * distance / GRID
    sine = t * (1 - t**2 / 6 + t**4 / 120 - t**6 / 5040)
    return int(SCALE * sine**2)


@cache
def exponential_lower(index):
    """Return a scaled lower bound for exp(-index/EXP_GRID)."""
    if index >= 20 * EXP_GRID:
        return 0
    subdivisions = 2**16
    denominator = subdivisions * EXP_GRID
    bound = SCALE * (denominator - index) // denominator
    for _ in range(16):
        bound = bound * bound // SCALE
    return bound


def certified(a, b, c, width):
    if a > b + width or b > c + width:
        return True
    # The empty gap after c is at least each of the other three.
    if a + c > GRID or b - a - width + c > GRID or 2*c - b - width > GRID:
        return True
    if c + width <= 3 * GRID // 16:
        return True

    lo = (0, a, b, c)
    hi = (0, a + width, b + width, c + width)
    sin_sum = 0
    squared = [0] * 4
    for i, j in combinations(range(4), 2):
        left = lo[j] - hi[i]
        right = hi[j] - lo[i]
        sin_sum += sine_squared_lower(max(0, min(left, GRID - right)))
        direct = max(left**2, right**2)
        shifted = max((GRID - left)**2, (GRID - right)**2)
        for cut in range(4):
            squared[cut] += shifted if i < cut <= j else direct

    phi_upper = 4 * SCALE - sin_sum
    gaussian_lower = 0
    denominator = 20 * GRID**2
    for value in squared:
        index = (129 * value * EXP_GRID + denominator - 1) // denominator
        gaussian_lower += exponential_lower(index)
    return phi_upper**3 <= 64 * SCALE**2 * gaussian_lower


def cover(a, b, c, width):
    if certified(a, b, c, width):
        return 1
    assert width > 1, (a, b, c)
    half = width // 2
    return 1 + sum(cover(a+i, b+j, c+k, half)
                   for i, j, k in product((0, half), repeat=3))


def theta_upper(u):
    points = product(range(-3, 4), repeat=4)
    finite = sum(u**sum(i*i for i in v) for v in points if sum(v) == 0)
    return finite + 8*u**16/(1-u**9) * (1+2*u/(1-u**3))**3


def check_margins():
    # On arcs of length 3/16, 3*sin(pi*x)^2 >= PARAMETER*x^2.
    slope = PI_LO * (1 - (PI_HI * 3 / 16)**2 / 6)
    assert 3 * slope**2 > PARAMETER
    leading = Fraction(84982, 10**6)
    assert leading**2 > 4*(PI_HI/PARAMETER)**3

    mass = Fraction(3, 4)**6
    for measure12, u, power, kept in (
        (Fraction(551, 500)**12, Fraction(29318, 100000), 1, 1),
        (Fraction(4, 3)**4, Fraction(29851, 100000), 118, 115),
    ):
        exponent = PI_LO**2 * measure12 / PARAMETER
        assert sum(exponent**j/factorial(j) for j in range(13)) > 1/u
        assert leading**power * theta_upper(u)**kept < mass**power


if __name__ == "__main__":
    check_margins()
    boxes = cover(0, 0, 0, GRID)
    print(f"{boxes} boxes checked; rational margins passed")
