# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Enumerate the first coefficients of the binary-relation determinant series."""

from itertools import product

from flint import fmpz_mat, fmpz_poly


def factors_of_signed_words(degree):
    for constant in (-1, 1):
        for middle in product((-1, 0, 1), repeat=degree-1):
            host = fmpz_poly([constant, *middle, 1])
            for factor, _ in host.factor()[1]:
                if not factor.is_cyclotomic():
                    yield tuple(map(int, factor.coeffs()))


def gram_determinant(coeffs, width):
    degree = len(coeffs)-1
    count = width-degree
    if count == 0:
        return 1
    # The (i,j) entry is the scalar product at displacement |i-j|.
    correlations = [
        sum(x*y for x, y in zip(coeffs, coeffs[h:])) for h in range(count)
    ]
    gram = fmpz_mat([[correlations[abs(i-j)] for j in range(count)]
                     for i in range(count)])
    return int(gram.det())


def golden_coefficients(width):
    """Expand z² / ((1-z²)(1-3z+z²)) by exact coefficient comparison."""
    coeffs = [0]*(width+1)
    for m in range(2, width+1):
        coeffs[m] = int(m == 2) + 3*coeffs[m-1]
        if m >= 3:
            coeffs[m] -= 3*coeffs[m-3]
        if m >= 4:
            coeffs[m] += coeffs[m-4]
        assert coeffs[m] == gram_determinant((-1, -1, 1), m)
    return coeffs


def main():
    expected = (
        9, 24, 16, 32, 45, 96, 121, 264, 256, 512, 841, 1856,
        2025, 4320, 4096, 8192, 14641,
    )
    max_width = 3+len(expected)
    golden_coefficients(max_width)
    factors = set()
    print("width distinct_factors minimum attaining_degrees")
    for degree in range(1, max_width//2+1):
        factors.update(factors_of_signed_words(degree))
        for width in (2*degree, 2*degree+1):
            if not 4 <= width <= max_width:
                continue
            scores = [(gram_determinant(p, width), len(p)-1) for p in factors]
            minimum = min(score for score, _ in scores)
            degrees = sorted({d for score, d in scores if score == minimum})
            assert minimum == expected[width-4]
            print(width, len(factors), minimum, ",".join(map(str, degrees)))


if __name__ == "__main__":
    main()
