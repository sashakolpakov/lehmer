"""Certify a finite-interval upper bound for the fair collision rate at tau**4."""

from fractions import Fraction

# tau is the unique root above 1 of this Salem polynomial.
def lehmer(value):
    return (value**10 + value**9 - value**7 - value**6 - value**5
            - value**4 - value**3 + value + 1)


def certify_base():
    lower, upper = Fraction(1176, 1000), Fraction(1177, 1000)
    assert lehmer(lower) < 0 < lehmer(upper)
    for _ in range(60):
        middle = (lower + upper) / 2
        if lehmer(middle) > 0:
            upper = middle
        else:
            lower = middle
    assert Fraction(LOWER, SCALE) < lower**4 <= upper**4 < Fraction(UPPER, SCALE)


SCALE = 10**9
LOWER = 1914450139
UPPER = 1914450140
CELLS = 200_000
ITERATIONS = 50
RHO = Fraction(328, 625)


def make_images(digit):
    """All possible image cells, after reflection and restriction to [0,1]."""
    images = []
    for i in range(CELLS):
        a = i + digit * CELLS
        b = a + 1
        shift = digit * CELLS * SCALE
        left = min(LOWER * a, UPPER * a) - shift
        right = max(LOWER * b, UPPER * b) - shift
        abs_left = max(0, left, -right)
        abs_right = max(right, -left)
        if abs_left > CELLS * SCALE:
            images.append((CELLS, CELLS))
        else:
            start = min(abs_left // SCALE, CELLS - 1)
            end = min(abs_right // SCALE, CELLS - 1)
            images.append((start, end))
    return images


def apply(values, images):
    """Four times the upper transition operator. The extra cell is a zero."""
    result = [0] * (CELLS + 1)
    for digit, cells in zip((-1, 0, 1), images):
        multiplicity = 2 if digit == 0 else 1
        for i, (start, end) in enumerate(cells):
            result[i] += multiplicity * max(values[start:end + 1])
    return result


def verify():
    certify_base()
    images = [make_images(digit) for digit in (-1, 0, 1)]
    values = [1] * CELLS + [0]
    for _ in range(ITERATIONS):
        values = apply(values, images)
    next_values = apply(values, images)
    assert min(values[:-1]) > 0
    best = 0
    for i in range(CELLS):
        assert next_values[i] * RHO.denominator <= 4 * RHO.numerator * values[i]
        if next_values[i] * values[best] > next_values[best] * values[i]:
            best = i
    ratio = Fraction(next_values[best], 4 * values[best])
    print(f"Maximum certified ratio {ratio} in cell {best}")
    print(f"Bound {RHO} across {CELLS} cells")


if __name__ == "__main__":
    verify()
