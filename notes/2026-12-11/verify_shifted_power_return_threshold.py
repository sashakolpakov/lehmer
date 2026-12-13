"""Certify the degree-six part of the shifted-power return threshold."""

from fractions import Fraction

from sympy import Poly, Rational, symbols

from verify_low_degree_binary_support import divides, newton_candidates


CAP = Fraction(38, 25)
VARIABLE = symbols("T")
EQUALITY_CUBICS = {(1, 0, -1, -1), (1, 0, 1, 1)}


def distance_squared_to_zero(left, right):
    if left <= 0 <= right:
        return 0
    return min(left**2, right**2)


def box_certifies_witness(x0, x1, y0, y1):
    radius_squared_upper = max(x0**2, x1**2) + max(y0**2, y1**2)
    shifted_squared_lower = (
        distance_squared_to_zero(x0 + 1, x1 + 1)
        + distance_squared_to_zero(y0, y1)
    )
    return shifted_squared_lower**3 > max(1, radius_squared_upper**10)


def has_witness(coefficients):
    polynomial = Poly.from_list(coefficients, gens=VARIABLE)
    real, nonreal = polynomial.intervals(all=True, eps=Rational(1, 256))
    for (left, right), _ in real:
        if box_certifies_witness(left, right, 0, 0):
            return True
    for (left, right), _ in nonreal:
        x0, y0 = left.as_real_imag()
        x1, y1 = right.as_real_imag()
        if box_certifies_witness(x0, x1, y0, y1):
            return True
    return False


def main():
    b = Fraction(203, 1000)
    assert 2**1444 * b**625 > 1
    assert (1 + 2 * (b + b**4 / (1 - b**5)))**2 < 2
    assert CAP**2662 < Fraction(1618, 1000)**2317
    cyclotomic_tests = [(1,) + (0,) * (j - 1) + (-1,) for j in range(1, 73)]
    lower_degree = []
    found_cubics = set()
    for degree in range(1, 7):
        current = []
        torsion = witnesses = exceptions = 0
        for coefficients in newton_candidates(degree, cap=CAP):
            if any(divides(small, coefficients) for small in lower_degree):
                continue
            current.append(coefficients)
            if any(divides(coefficients, test) for test in cyclotomic_tests):
                torsion += 1
            elif coefficients in EQUALITY_CUBICS:
                exceptions += 1
                found_cubics.add(coefficients)
            elif has_witness(coefficients):
                witnesses += 1
            else:
                raise ValueError(f"missing strict root inequality for {coefficients}")
        lower_degree.extend(current)
        print(degree, torsion, witnesses, exceptions)
    assert found_cubics == EQUALITY_CUBICS


if __name__ == "__main__":
    main()
