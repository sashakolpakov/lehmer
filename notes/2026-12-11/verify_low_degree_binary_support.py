"""Exact certificates for bounded-measure algebraic units of degree at most six."""

from collections import Counter
from fractions import Fraction
from math import comb

CAP = Fraction(29, 20)


def graeffe(poly):
    """Monic polynomial on the squares of all the roots, in descending order."""
    ascending = poly[::-1]
    degree = len(poly) - 1
    even, odd = ascending[::2], ascending[1::2]
    result = [0] * (degree + 1)
    for i, a in enumerate(even):
        for j, b in enumerate(even):
            result[i + j] += a * b
    for i, a in enumerate(odd):
        for j, b in enumerate(odd):
            result[i + j + 1] -= a * b
    return tuple((-1) ** degree * c for c in result[::-1])


def newton_candidates(degree, cap=CAP):
    limits = [0] + [
        int(degree - 2 + cap**k + cap**-k) for k in range(1, 17)
    ]

    def test_sums(poly):
        sums = [0]
        for k in range(1, len(limits)):
            value = -sum(poly[i] * sums[k - i] for i in range(1, min(k, degree + 1)))
            if k <= degree:
                value -= k * poly[k]
            if abs(value) > limits[k]:
                return False
            sums.append(value)
        return True

    def extend(prefix, sums):
        k = len(prefix)
        known = sum(prefix[i] * sums[k - i] for i in range(1, k))
        low = (-limits[k] - known + k - 1) // k
        high = (limits[k] - known) // k
        for coefficient in ((1, -1) if k == degree else range(low, high + 1)):
            value = -known - k * coefficient
            if abs(value) > limits[k]:
                continue
            poly = prefix + (coefficient,)
            if k < degree:
                yield from extend(poly, sums + [value])
                continue
            inverse = tuple(coefficient * c for c in poly[::-1])
            if not (test_sums(poly) and test_sums(inverse)):
                continue
            power = poly
            for r in range(1, 11):
                power = graeffe(power)
                m = 2**r
                if any(
                    abs(c) * cap.denominator**m > comb(degree, i) * cap.numerator**m
                    for i, c in enumerate(power)
                ):
                    break
            else:
                yield poly

    yield from extend((1,), [0])


def divides(divisor, dividend):
    pending = list(dividend)
    for i in range(len(pending) - len(divisor) + 1):
        first = pending[i]
        for j, c in enumerate(divisor):
            pending[i + j] -= first * c
    return not any(pending)


def signed_polynomials():
    for m in range(1, 51):
        yield (1,) + (0,) * (m - 1) + (-1,), "torsion"
    for m in range(2, 51):
        for k in range(1, m):
            for a in (1, -1):
                for b in (1, -1):
                    terms = [0] * (m + 1)
                    terms[0], terms[m - k], terms[m] = 1, a, b
                    yield tuple(terms), "trinomial"


def has_large_real_root(poly):
    """A real root beyond 4/3 up to change of sign and inversion."""
    for coefficients in (poly, tuple(poly[-1] * c for c in poly[::-1])):
        for sign in (1, -1):
            numerator = sum(c * sign**i * 4 ** (len(poly) - 1 - i) * 3**i
                            for i, c in enumerate(coefficients))
            if numerator <= 0:
                return True
    return False


def main():
    known = []
    tests = list(signed_polynomials())
    for degree in range(1, 7):
        counts = Counter()
        current = []
        for poly in newton_candidates(degree):
            if any(divides(f, poly) for f in known):
                continue
            current.append(poly)
            certificate = next((kind for test, kind in tests if divides(poly, test)), None)
            if certificate is None and has_large_real_root(poly):
                certificate = "real"
            if certificate is None:
                raise ValueError(f"missing certificate for {poly}")
            reciprocal = poly == tuple(poly[-1] * c for c in poly[::-1])
            allowed_reciprocal = {(1, 0, -1, sign, -1, 0, 1) for sign in (1, -1)}
            if reciprocal and certificate != "torsion" and poly not in allowed_reciprocal:
                raise ValueError(f"unlisted reciprocal survivor: {poly}")
            counts[certificate] += 1
        known.extend(current)
        print(degree, *(counts[k] for k in ("torsion", "trinomial", "real")))


if __name__ == "__main__":
    main()
