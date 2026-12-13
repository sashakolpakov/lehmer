"""Verify the exact optimizers in (10) through five sites using word factors."""

from fractions import Fraction
from itertools import product

from sympy import Poly, symbols


def possible_factors(width):
    variable = symbols("x")
    factors = set()
    for degree in range(1, width):
        for middle in product(range(-2, 3), repeat=degree - 1):
            for leading, constant in product((1, 2), (-2, -1, 1, 2)):
                word = Poly.from_list((leading, *middle, constant), variable)
                for factor, _ in word.factor_list()[1]:
                    if not factor.is_cyclotomic:
                        factors.add(tuple(map(int, factor.all_coeffs())))
    return factors


def scaled_powers(coefficients, width):
    # For a root alpha with leading coefficient a, use integral coordinates
    # of a^(width-1) alpha^i in the power basis of y = a alpha.
    leading = coefficients[0]
    degree = len(coefficients) - 1
    relation = [
        coefficients[degree - i] * leading ** (degree - i - 1)
        for i in range(degree)
    ]
    power = (1,) + (0,) * (degree - 1)
    weights = []
    for i in range(width):
        weights.append(tuple(leading ** (width - 1 - i) * v for v in power))
        shifted = (0,) + power[:-1]
        power = tuple(v - power[-1] * c for v, c in zip(shifted, relation))
    return weights


def support_sizes(weights, alphabet):
    supports = [{(0,) * len(weights[0])}]
    for mask in range(1, 1 << len(weights)):
        bit = mask & -mask
        earlier = supports[mask ^ bit]
        weight = weights[bit.bit_length() - 1]
        supports.append({
            tuple(v + digit * w for v, w in zip(value, weight))
            for value in earlier
            for digit in range(alphabet)
        })
    return list(map(len, supports))


def solve_width(width):
    worst = [Fraction(3, 2) ** m.bit_count() for m in range(1 << width)]
    for factor in possible_factors(width):
        weights = scaled_powers(factor, width)
        binary = support_sizes(weights, 2)
        ternary = support_sizes(weights, 3)
        for mask in range(len(worst)):
            worst[mask] = min(worst[mask], Fraction(ternary[mask], binary[mask]))
    best = max(worst)
    masks = [
        tuple(i for i in range(width) if mask & (1 << i))
        for mask, score in enumerate(worst) if score == best
    ]
    return best, masks


if __name__ == "__main__":
    expected = [
        (Fraction(3, 2), [(0,)]),
        (Fraction(7, 4), [(0, 1)]),
        (Fraction(15, 8), [(0, 1, 2)]),
        (Fraction(21, 8), [(0, 1, 3), (0, 2, 3)]),
        (Fraction(49, 16), [(0, 1, 3, 4)]),
    ]
    for width, certificate in enumerate(expected, start=1):
        result = solve_width(width)
        assert result == certificate, (width, result)
        print(f"U={width}  K={result[0]}  maximizers={result[1]}")
