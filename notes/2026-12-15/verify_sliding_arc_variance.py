"""Check the variance integral against circle configurations and a prime cycle."""
from fractions import Fraction
from math import cos, fsum, log, pi, sin
from itertools import combinations


def count_variance(points, length):
    """Integrate the squared centered count over the cells of the starting point."""
    size = len(points)
    stops = sorted({Fraction(0), Fraction(size), *points,
                    *((point - length) % size for point in points)})
    total = Fraction(0)
    for left, right in zip(stops, stops[1:]):
        start = (left + right) / 2
        count = sum((point - start) % size < length for point in points)
        total += (right - left) * (count - length) ** 2
    return total / size


def variance_excess(points, length):
    fractional = length % 1
    return count_variance(points, length) - fractional * (1 - fractional)


def check_circle(points):
    size = len(points)
    half = Fraction(size, 2)
    distances = [min(abs(x-y), size-abs(x-y)) for x, y in combinations(points, 2)]
    target = log(size) - 2 * fsum(log(2*sin(pi*distance/size))
                                  for distance in distances) / size
    stops = sorted({Fraction(0), half, *distances, *range(1, size//2+1)})
    terms = []
    for left, right in zip(stops, stops[1:]):
        first = variance_excess(points, left)
        last = variance_excess(points, right)
        assert variance_excess(points, (left+right)/2) == (first+last)/2
        assert min(first, last) >= 0
        if first == last == 0:
            continue
        slope = (last-first)/(right-left)

        def primitive(t, value):
            angle = pi*t/size
            return float(slope)*log(sin(angle)) - float(value)*(pi/size)*cos(angle)/sin(angle)

        terms.append(primitive(right, last) - primitive(left, first))
    assert abs(fsum(terms)-target) < 1e-9
    local = 2 * fsum(-log(s)-1+s for s in distances if s < 1) / size
    dyadic = fsum(float(count_variance(points, 2**j)) / 2**j
                  for j in range(size.bit_length()) if 2**j <= half)
    assert local+dyadic <= 10*target+9+1e-9
    assert target <= pi**2/4*(local+4+28*dyadic)+1e-9


def check_prime():
    prime, y = 1000000007, 201833947
    coefficients = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    d = len(coefficients)-1
    assert sum(c*pow(y, j, prime) for j, c in enumerate(coefficients)) % prime == 0
    # Compare by word, so all prime collisions are checked, including their labels.
    residues, remainders = [0], [(0,)*d]
    column = (1,)+(0,)*(d-1)
    for j in range(13):
        step = pow(y, j, prime)
        residues += [(value+step) % prime for value in residues]
        remainders += [tuple(a+b for a, b in zip(row, column)) for row in remainders]
        column = tuple((column[i-1] if i else 0) - column[-1]*coefficients[i]
                       for i in range(d))
    observed = {}
    for residue, remainder in zip(residues, remainders):
        assert observed.setdefault(residue, remainder) == remainder
    assert len(observed) == len(set(remainders)) == 7658
    assert 10**10 * Fraction(6, 5)**18 < 2**10 * 1332031009
    assert Fraction(1051, 1000)**62 < Fraction(128, 5)
    assert Fraction(128, 5)**2 < Fraction(5, 4)**31
    assert Fraction(1051, 1000)**2 > Fraction(21, 20)**2 * (1 + Fraction(1, 8000))


if __name__ == "__main__":
    for size in (2, 5, 8, 13):
        grid = [Fraction(i) for i in range(size)]
        check_circle(grid)
        check_circle([x + Fraction((i*i+1) % 5, 20) for i, x in enumerate(grid)])
    check_circle([Fraction(0), Fraction(1, 500), Fraction(3, 100),
                  Fraction(1), Fraction(29, 10), Fraction(9, 2)])
    check_prime()
    print("Nine variance integrals, dyadic bounds and the labeled prime example passed.")
