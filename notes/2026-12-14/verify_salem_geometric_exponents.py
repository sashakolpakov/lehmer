"""Exact reciprocal-factor check for affine geometric exponent sets.

Run with Python and python-flint. The default covers at most two expanding
conjugates. Pass --salem to reproduce the shorter one-exterior enumeration.
"""

from argparse import ArgumentParser
from itertools import combinations
from math import gcd

from flint import arb, fmpz_poly, nmod_poly


DEGREE_BOUNDS = [(128, 250), (512, 340), (2048, 450), (8192, 575), (32768, 725)]


def verify_height_bounds():
    for degree, denominator in DEGREE_BOUNDS + [(100000, 850)]:
        z = arb(degree).log()
        assert (z.log() / z) ** 3 * denominator > 8
    for degree, denominator in [(40000, 400), (250000, 500), (320000, 500)]:
        z = arb(degree).log()
        assert (z.log() / z) ** 3 * denominator > 4


def eligible_supports(salem):
    max_span, max_numerator, gap_bound, exponent = (
        (12, 31, 2400, 1200) if salem else (13, 46, 5800, 2550)
    )
    for index_span in range(3, max_span + 1):
        for numerator in range(2, max_numerator + 1):
            min_gap = numerator ** (index_span - 1)
            if min_gap >= gap_bound or 20**min_gap >= index_span**exponent:
                break
            for denominator in range(1, numerator):
                if gcd(numerator, denominator) != 1:
                    continue
                scale = numerator - denominator
                values = [
                    (numerator**j * denominator ** (index_span - j)
                     - denominator**index_span) // scale
                    for j in range(index_span + 1)
                ]
                for size in range(4, index_span + 2):
                    for middle in combinations(range(1, index_span), size - 2):
                        if gcd(index_span, *middle) != 1:
                            continue
                        gap = values[-1] - values[middle[-1]]
                        if 20**gap < (size - 1)**exponent:
                            yield [values[j] for j in (0, *middle, index_span)]


def check_signings(positions, salem):
    count = 1 << (len(positions) - 1)
    binary = nmod_poly([], 2)
    for j in positions:
        binary[j] = 1
    degree = binary.gcd(binary.reverse()).degree()
    if degree < 4:
        return count, 0

    # The binary gcd bounds the degree of every reciprocal factor of a signing.
    # The proof gives log(house) > 1 / house_denominator at this degree.
    house_denominator = 850
    for degree_cap, denominator in DEGREE_BOUNDS:
        if degree <= degree_cap:
            house_denominator = denominator
            break
    gap = positions[-1] - positions[-2]
    if not salem and 20**gap >= (len(positions) - 1) ** (3 * house_denominator):
        return count, 0

    modulus = 65537
    reduced = nmod_poly([], modulus)
    for j in positions:
        reduced[j] = 1
    integer_checks = 0
    for word in range(count):
        if word:
            # This is the changed bit in a reflected Gray-code traversal.
            flip = (word & -word).bit_length() - 1
            j = positions[flip]
            reduced[j] = -reduced[j]
        if reduced.gcd(reduced.reverse()).degree() < 4:
            continue
        coefficients = [0] * (positions[-1] + 1)
        for j in positions:
            coefficients[j] = 1 if int(reduced[j]) == 1 else -1
        polynomial = fmpz_poly(coefficients)
        common = polynomial.gcd(fmpz_poly(coefficients[::-1]))
        integer_checks += 1
        if common.degree() >= 4:
            if any(not factor.is_cyclotomic() for factor, _ in common.factor()[1]):
                raise AssertionError((positions, coefficients, common))
    return count, integer_checks


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--salem", action="store_true", help="check the one-exterior bounds")
    salem = parser.parse_args().salem
    verify_height_bounds()
    supports = signings = integer_checks = 0
    for positions in eligible_supports(salem):
        supports += 1
        count, checks = check_signings(positions, salem)
        signings += count
        integer_checks += checks
    expected = (1005, 54016, 3204) if salem else (2154, 169736, 2152)
    assert (supports, signings, integer_checks) == expected
    print(f"{supports} supports, {signings} signings, {integer_checks} integer gcds")
