"""Certify the signed spacing pressure at the four neutral Lehmer conjugates."""

from fractions import Fraction as Q
from math import ceil, factorial


LENGTH = 8192
GAP = 15
PHASES = 1024
GRID = 8192
SCALE = 1 << 36
LAMBDA = Q(12633, 10000)
PI_LO = Q(3141592653589793, 10**15)
PI_HI = PI_LO + Q(1, 10**15)
ANGLE_DENOM = 10**9
ANGLE_NUMS = [174485970, 297215614, 381277082, 446150494]


def positive_cosine(turns):
    """Upper bound on cos(2 pi turns) in the first quadrant."""
    x2 = (2 * PI_LO * turns) ** 2
    term = result = Q(1)
    for j in range(1, 13):
        term *= -x2 / (2 * j * (2 * j - 1))
        result += term
    return result


def trace_polynomial(x):
    return x**5 + x**4 - 5*x**3 - 5*x**2 + 4*x + 3


def check_angle_brackets():
    # At these angular endpoints the approximation error in the cosine is
    # < 1e-14 by the first omitted term and the rational pi enclosure.
    # On [-2,2] the derivative of the trace polynomial is smaller than 200.
    for a in ANGLE_NUMS:
        values = []
        for num in (a - 1, a + 1):
            turns = Q(num, ANGLE_DENOM)
            cosine = (positive_cosine(turns) if turns <= Q(1, 4)
                      else -positive_cosine(Q(1, 2) - turns))
            value = trace_polynomial(2 * cosine)
            assert abs(value) > Q(1, 10**10)
            values.append(value)
        assert values[0] * values[1] < 0


def weight_table():
    quarter = GRID // 4
    entries = []
    for j in range(quarter + 1):
        c = Q(ceil(10**9 * positive_cosine(Q(j, GRID))), 10**9)
        assert 0 <= c <= 1
        hyperbolic = sum(c**(2*k) / factorial(2*k) for k in range(7))
        hyperbolic += Q(2, factorial(14))
        weight = 2 * Q(2718281829, 10**9) * hyperbolic
        entries.append(ceil(SCALE * weight / LAMBDA**GAP))
    return [entries[min(j % (2*quarter), 2*quarter - j % (2*quarter))]
            for j in range(GRID)]


def verify_windows():
    weights = weight_table()
    zeros = ceil(SCALE / LAMBDA)
    initial = [0] * GAP
    for j in range(1 - GAP, 1):
        initial[j % GAP] = ceil(SCALE * LAMBDA**(-j))
    for a in ANGLE_NUMS:
        shifts = [((2*j*a*GRID + ANGLE_DENOM) // (2*ANGLE_DENOM)) % GRID
                  for j in range(LENGTH)]
        largest = 0
        for start in range(0, GRID, GRID // PHASES):
            states = initial.copy()
            last = states[0]
            slot = 0
            for shift in shifts:
                slot = (slot + 1) % GAP
                weight = weights[(start + shift) % GRID]
                last = (zeros*last + weight*states[slot] + SCALE - 1) // SCALE
                states[slot] = last
            largest = max(largest, last)
        assert largest < SCALE
        print(a, largest, SCALE)


if __name__ == "__main__":
    assert GRID % PHASES == 0
    check_angle_brackets()
    verify_windows()
    angle_error = PI_HI/PHASES + PI_HI/GRID + 2*PI_HI*LENGTH/ANGLE_DENOM
    pressure_error = angle_error * ceil(LENGTH/GAP) / LENGTH
    assert pressure_error < Q(234, 10**6)
    print("All four block bounds and their angular error bounds passed.")
