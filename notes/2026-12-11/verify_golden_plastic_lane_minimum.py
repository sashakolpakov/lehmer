"""Exact enumeration of the adjacent-width minima using python-flint."""

from itertools import product

from flint import fmpz_poly


def short_return_factors():
    factors = set()
    for degree in range(2, 9):
        for constant in (-1, 1):
            for middle in product((-1, 0, 1), repeat=degree-1):
                host = fmpz_poly([constant, *middle, 1])
                for factor, _ in host.factor()[1]:
                    coefficients = tuple(map(int, factor.coeffs()))
                    reciprocal = tuple(coefficients[0] * c for c in reversed(coefficients))
                    if len(coefficients) >= 3 and coefficients != reciprocal:
                        factors.add(coefficients)
    return factors


def native_counts(polynomial):
    """Injectively encode the power-basis coordinates of each binary word."""
    degree = len(polynomial) - 1
    vector = (1,) + (0,) * (degree - 1)
    vectors = []
    for _ in range(12):
        vectors.append(vector)
        vector = tuple(x - vector[-1] * c for x, c in zip((0, *vector[:-1]), polynomial[:-1]))

    coordinate_bound = max(sum(abs(c) for c in row) for row in zip(*vectors))
    radix = 2 * coordinate_bound + 1
    values = {0}
    counts = [1]
    for column in vectors:
        weight = sum(c * radix**i for i, c in enumerate(column))
        values.update({v + weight for v in values})
        counts.append(min(512, len(values)))
        if len(values) >= 512:
            break
    return counts + [512] * (13 - len(counts))


def minimal_pairs(points):
    return {point for point in points if not any(
        a <= point[0] and b <= point[1] and (a, b) != point
        for a, b in points
    )}


def main():
    golden = native_counts((-1, -1, 1))
    plastic = native_counts((-1, -1, 0, 1))
    assert golden[:10] == [1, 2, 4, 7, 12, 20, 33, 54, 88, 143]
    assert plastic == [1, 2, 4, 8, 14, 24, 38, 59, 90, 134, 196, 282, 402]
    factors = short_return_factors()
    assert len(factors) == 4926
    profiles = [native_counts(p) for p in factors]
    # Any missing factor has independent binary words on its first nine sites.
    profiles.append([min(2**m, 512) for m in range(13)])
    for width in range(12):
        pairs = {tuple(profile[width:width+2]) for profile in profiles}
        expected = minimal_pairs({tuple(profile[width:width+2]) for profile in (golden, plastic)})
        assert minimal_pairs(pairs) == expected, width
    print('Verified all 12 adjacent-width minima over 4926 nonreciprocal factors and the independent case.')


if __name__ == '__main__':
    main()
