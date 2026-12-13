"""Check the dyadic square-root test and first widths at two odd radicals."""

from collections import defaultdict
from itertools import product

from sympy import Poly, symbols


def graeffe(coefficients):
    degree = len(coefficients) - 1
    result = [0] * (degree + 1)
    for i, a in enumerate(coefficients):
        for j, b in enumerate(coefficients):
            if i % 2 == j % 2:
                result[(i + j) // 2] += (-1) ** (degree + i) * a * b
    return tuple(result)


def check_dyadic():
    variable = symbols("x")
    classes = 0
    lifts = 0
    for degree in range(1, 7):
        images = defaultdict(set)
        for body in product(range(4), repeat=degree):
            coeffs = body + (1,)
            reduced = tuple(a % 2 for a in coeffs)
            images[reduced].add(tuple(a % 8 for a in graeffe(coeffs)))
            lifts += 1
        for reduced, image in images.items():
            if not reduced[0]:
                continue
            polynomial = Poly.from_list(reduced[::-1], variable, modulus=2)
            factors = polynomial.factor_list()[1]
            if any(exponent > 1 for _, exponent in factors):
                continue
            assert len(image) == 2 ** (degree - len(factors))
            mod_four = {tuple(a % 4 for a in vector) for vector in image}
            assert len(mod_four) == 1
            classes += 1
    shifted = (-1, 12, -31, 27, -9, 1)
    forced = graeffe(tuple(a % 2 for a in shifted))
    assert tuple((a - b) % 4 for a, b in zip(shifted, forced)) == (0, 2, 0, 0, 2, 0)
    print(f"Verified {lifts} Graeffe inputs and {classes} unramified unit classes.")


def add(v, w, scale=1):
    return tuple(a + scale * b for a, b in zip(v, w))


def multiply(v, w, modulus):
    degree = len(modulus) - 1
    coefficients = [0] * (2 * degree - 1)
    for i, a in enumerate(v):
        for j, b in enumerate(w):
            coefficients[i + j] += a * b
    for i in reversed(range(degree, len(coefficients))):
        leading = coefficients[i]
        if leading:
            for j, coefficient in enumerate(modulus[:-1]):
                coefficients[i - degree + j] -= leading * coefficient
    return tuple(coefficients[:degree])


def first_width(base_polynomial, q, root_offset, maximum):
    h = (q - 1) // 2
    degree = q * (len(base_polynomial) - 1)
    modulus = [0] * (degree + 1)
    modulus[::q] = base_polynomial
    variable = symbols("x")
    assert Poly.from_list(modulus[::-1], variable).is_irreducible
    root = [0] * degree
    root[h + 1] = root_offset
    root[h + 1 + q] = 1
    z = (0, 1) + (0,) * (degree - 2)
    assert multiply(root, root, modulus) == z

    zero = (0,) * degree
    one = (1,) + zero[1:]
    signed = {zero}
    root_times_signed = {zero}
    position = one
    for t in range(1, maximum + 1):
        root_position = multiply(root, position, modulus)
        signed = {add(word, position, digit) for word in signed for digit in (-1, 0, 1)}
        root_times_signed = {
            add(word, root_position, digit)
            for word in root_times_signed for digit in (-1, 0, 1)
        }
        if len(signed & root_times_signed) > 1:
            return t
        position = multiply(position, z, modulus)
    return None


if __name__ == "__main__":
    check_dyadic()
    for q in (3, 5):
        assert first_width((1, -3, 1), q, -2, q + 1) == q + 1
        h = (q - 1) // 2
        assert first_width((-1, 1, -2, 1), q, -1, q + h + 1) == q + h + 1
        print(f"At q={q}, verified first widths {q + 1} and {q + h + 1}.")
