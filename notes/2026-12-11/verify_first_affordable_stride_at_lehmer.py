"""Certify the neutral conjugate test for the first 17 strides at Lehmer's number."""

from sympy import Poly, Rational, symbols


def sign_on_interval(polynomial, left, right):
    lower = upper = 0
    for coefficient in polynomial.all_coeffs():
        products = (lower * left, lower * right, upper * left, upper * right)
        lower = min(products) + coefficient
        upper = max(products) + coefficient
    if lower > 0:
        return 1
    if upper < 0:
        return -1
    raise ArithmeticError("Root isolation did not determine the sign")


def main():
    x = symbols("x")
    trace = Poly(x**5 + x**4 - 5*x**3 - 5*x**2 + 4*x + 3, x)
    intervals = trace.intervals(eps=Rational(1, 10**12))
    neutral = [(lo, hi) for (lo, hi), _ in intervals if -2 < lo <= hi < 2]
    if len(neutral) != 4:
        raise ArithmeticError("Expected four neutral conjugate pairs")
    variable = Poly(x, x)
    previous, current = Poly(2, x), variable
    counts = []
    for index in range(2, 35):
        previous, current = current, (variable * current - previous) % trace
        if index % 2 == 0:
            test = 2 * current - 1
            counts.append(sum(sign_on_interval(test, lo, hi) > 0 for lo, hi in neutral))
    if counts.index(4) + 1 != 17:
        raise ArithmeticError(f"Unexpected first simultaneous success: {counts}")
    print("Number of neutral pairs passing for strides 1 through 17:", counts)


if __name__ == "__main__":
    main()
