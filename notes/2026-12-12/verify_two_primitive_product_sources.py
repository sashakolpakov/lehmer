"""Check the hypotheses of the ordinary product bound for two degree-18 units."""
from math import prod

from sympy import Poly, Rational, symbols

T = symbols("T")


def squared_coordinate_bounds(low, high):
    smallest = 0 if low <= 0 <= high else min(low**2, high**2)
    return smallest, max(low**2, high**2)


def squared_modulus_bounds(box):
    low, high = box
    real_low, imag_low = low.as_real_imag()
    real_high, imag_high = high.as_real_imag()
    a, b = squared_coordinate_bounds(real_low, real_high)
    c, d = squared_coordinate_bounds(imag_low, imag_high)
    return a + c, b + d


def check_source(half, expanding_count, measure_bound):
    original = Poly.from_list(half + half[-2::-1], gens=T)
    assert original.is_irreducible
    # T^k + T^-k as a polynomial in T + T^-1.
    degree = len(half) - 1
    traces = [Poly(2, T), Poly(T, T)]
    for _ in range(2, degree + 1):
        traces.append(Poly(T, T) * traces[-1] - traces[-2])
    trace_poly = Poly(half[-1], T)
    for k in range(1, degree + 1):
        trace_poly += half[degree-k] * traces[k]
    assert original.eval(-1) and original.eval(1)
    neutral_pairs = int(trace_poly.count_roots(-2, 2))
    assert degree - neutral_pairs == expanding_count

    real, nonreal = original.intervals(all=True, eps=Rational(1, 2000))
    upper = []
    for box, multiplicity in real + nonreal:
        low, high = squared_modulus_bounds(box)
        if low > 1:
            upper.extend([high] * multiplicity)
    assert len(upper) == expanding_count
    assert prod(upper) < measure_bound**2
    assert measure_bound**expanding_count < 2 and measure_bound**2 < 2
    print(f"Degree {2*degree}, {expanding_count} expanding, {2*neutral_pairs} neutral, M < {measure_bound}.")


if __name__ == "__main__":
    check_source([1, 1, 1, 0, 0, -1, 0, -1, 0, -1], 2, Rational(121, 100))
    check_source([1, 1, 1, 0, -1, -1, -1, 0, 0, 1], 3, Rational(123, 100))
