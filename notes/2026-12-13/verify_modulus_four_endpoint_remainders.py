"""Check the two endpoint remainder tests and factor every survivor."""

from itertools import product

from sympy import Poly, Symbol

MAX_DEGREE = 14


def ternary_remainder(power, modulus, ones):
    # The actual remainder coefficients have magnitude <= 2^(d+1).
    # The base 2^(d+5) therefore separates all signed digits.
    value = power % modulus
    if 2 * value > modulus:
        value -= modulus
    packed = value + ones
    # In each digit the permitted shifted values are 0, 1, and 2.
    return packed >= 0 and not (packed & ~(3 * ones) or packed & (packed >> 1) & ones)


def endpoint_filter(coefficients, powers, ones, modulus):
    degree = len(coefficients) - 1
    return all(
        ternary_remainder(powers[degree + j], modulus, ones)
        for j, coefficient in enumerate(coefficients)
        if coefficient
    )


def check_degree(degree):
    base = 1 << (degree + 5)
    powers = [base**i for i in range(2 * degree + 1)]
    ones = sum(powers[:degree])
    # Precompute the two halves of the input. The last power is the cheapest
    # necessary test and discards almost all inputs before building a tuple.
    cut = degree // 2
    low = [
        (tuple(digits), sum(c * powers[i + 1] for i, c in enumerate(digits)))
        for digits in product((-1, 0, 1), repeat=cut)
    ]
    x = Symbol("x")
    survivors = 0
    for high in product((-1, 0, 1), repeat=degree - cut - 1):
        leading = powers[degree] + sum(c * powers[cut + i + 1] for i, c in enumerate(high))
        for bottom, encoded in low:
            for constant in (-1, 1):
                modulus = leading + encoded + constant
                if not ternary_remainder(powers[2 * degree], modulus, ones):
                    continue
                coefficients = (constant,) + bottom + high + (1,)
                if sum(c != 0 for c in coefficients) == 2:
                    continue
                if not endpoint_filter(coefficients, powers, ones, modulus):
                    continue
                reverse = tuple(constant * c for c in reversed(coefficients))
                reverse_modulus = sum(c * powers[i] for i, c in enumerate(reverse))
                if not endpoint_filter(reverse, powers, ones, reverse_modulus):
                    continue
                polynomial = Poly.from_list(list(reversed(coefficients)), x)
                factors = polynomial.factor_list()[1]
                if any(not factor.is_cyclotomic for factor, _ in factors):
                    raise AssertionError(f"Unresolved polynomial: {polynomial.as_expr()}")
                survivors += 1
    return survivors


if __name__ == "__main__":
    for degree in range(2, MAX_DEGREE + 1):
        print(f"degree {degree}: {check_degree(degree)} cyclotomic products", flush=True)
