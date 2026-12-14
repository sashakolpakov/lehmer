"""Rational certificate for eight independent permutations at H >= log(2)/5.

Coordinates of a vertex are counts (minus, zero, plus) with common
denominator d. Triangles tile the closed simplex. Only integer arithmetic
and the standard library's rational arithmetic enter the tests.
"""

from fractions import Fraction
from functools import lru_cache
from math import ceil, comb, factorial


def product(left, right):
    out = [0] * (len(left) + len(right) - 1)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            out[i + j] += x * y
    return out


def nonnegative_bernstein(row, depth=0):
    # The polynomial lies between its Bernstein coefficients. If necessary
    # use de Casteljau at 1/2, clearing the powers of two in each child.
    if min(row) >= 0:
        return True
    if row[0] < 0 or row[-1] < 0 or depth == 12:
        return False
    left = []
    right = []
    while row:
        shift = len(row) - 1
        left.append(row[0] << shift)
        right.append(row[-1] << shift)
        row = [a + b for a, b in zip(row, row[1:])]
    return (nonnegative_bernstein(left, depth + 1)
            and nonnegative_bernstein(right[::-1], depth + 1))


def dominates(lhs, lhs_den, rhs, rhs_den):
    size = max(len(lhs), len(rhs))
    diff = [0] * size
    for i, c in enumerate(lhs):
        diff[i] += c * rhs_den
    for i, c in enumerate(rhs):
        diff[i] -= c * lhs_den
    assert diff[0] == 0
    poly = diff[1:]  # Divide by u and check the endpoint derivative too.
    n = len(poly) - 1
    row = [sum(c * comb(i, j) * (factorial(n) // comb(n, j))
               for j, c in enumerate(poly[:i+1])) for i in range(n + 1)]
    return nonnegative_bernstein(row)


def theta_capacity(q):
    # 2^(8/5) > 97/32. Round q^(97/32) up to a rational with denominator 10^6.
    assert Fraction(97, 32)**5 < 2**8
    lo, hi = 0, 10**6
    target = q**97
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if Fraction(mid, 10**6)**32 >= target:
            hi = mid
        else:
            lo = mid
    v = Fraction(hi, 10**6)
    # The first neglected square is 16 with all ensuing gaps at least 9.
    lower = 1 + 2 * sum(q**(k*k) for k in range(1, 6))
    upper = 1 + 2 * (v + v**4 + v**9 + v**16 / (1 - v**9))
    # exp(8J) has a strict safety factor 10001/10000 over the capacity.
    return int(10**6 * (lower / upper)**2 * Fraction(10000, 10001))


def angular_polynomials(q):
    # For u=sin^2(pi y), Jacobi gives K_q(y)=prod(1-c_j u) at odd
    # j, c_j=4 q^j/(1+q^j)^2. The tail product is >=1-u sum c_j.
    scale = 10**5
    coeffs = [ceil(scale * 4 * q**i / (1 + q**i)**2) for i in (1, 3, 5)]
    coeffs.append(ceil(scale * 4 * q**7 / (1 - q*q)))
    assert max(coeffs) < scale
    k1, k2 = [1], [1]
    for c in coeffs:
        k1 = product(k1, [scale, -c])
        k2 = product(k2, [scale, -4*c, 4*c])  # Replace u by 4u(1-u).
    return k1, k2, product(k1, k2), scale**len(coeffs)


def simplex_entropy_cap(vertices, d):
    # The divergence from the centroid gives exp(h)^d <= (3d)^d /
    # prod U_i^v_i at each vertex, and the corresponding logarithmic
    # upper bound is linear on the triangle. Independently exp(h)<=3.
    sums = tuple(map(sum, zip(*vertices)))
    least = min(sums[0]**v[0] * sums[1]**v[1] * sums[2]**v[2] for v in vertices)
    return min((3*d)**d, 3**d * least), least


@lru_cache(None)
def powers_at_width(values, d):
    return tuple(pow(x, d) for x in values)


def select_profile(capacities, upper_num, upper_den, d):
    # Capacities appear in increasing order. The common denominator is 10^6.
    target = 10**(6*d) * upper_num
    powers = powers_at_width(capacities, d)
    lo, hi = -1, len(capacities)
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if powers[mid] * upper_den >= target:
            hi = mid
        else:
            lo = mid
    assert hi < len(capacities)
    return hi


def fourier_certificate(vertices, d, parameters):
    # A=z(1-z), B=pn. Both attain a minimum at a vertex: A is concave,
    # while B is log-concave (extend to zero probabilities by continuity).
    a = min(z * (d-z) for _, z, _ in vertices)
    b = min(m * p for m, _, p in vertices)
    den = d*d
    quad = [den, -4*(a + 4*b), 16*b]
    square = product(quad, quad)
    k1, k2, k12, kd = parameters
    for law, poly in enumerate((k1, k2), start=1):
        if dominates(poly, kd, square, den**2):
            return law
    if dominates(k12, kd**2, product(square, square), den**4):
        return 3
    return 0


def bisect_edges(vertices):
    a, b, c = vertices
    def add(x, y):
        return tuple(i + j for i, j in zip(x, y))
    ab, bc, ca = add(a,b), add(b,c), add(c,a)
    return ((add(a,a), ab, ca), (ab, add(b,b), bc),
            (ca, bc, add(c,c)), (ab, bc, ca))


def check_sparse():
    # At theta=1/40 using the long-translate density rho=17/360, formula (1) times
    # (2e/theta)^s costs F(theta)^s up to its polynomial factor.
    # F increases and F(1/40)=80*(377/680)^4*exp(-2.8).
    x = Fraction(14, 5)
    exp_lower = sum(x**j / factorial(j) for j in range(12))
    assert 80 * Fraction(377, 680)**4 / exp_lower < Fraction(47, 100)


def main():
    check_sparse()
    q_grid = ([Fraction(i, 2000) for i in range(1, 201)]
              + [Fraction(i, 200) for i in range(21, 118)])
    profiles = [(theta_capacity(q), angular_polynomials(q)) for q in q_grid]
    capacities = tuple(cap for cap, _ in profiles)
    assert list(capacities) == sorted(capacities)
    assert capacities[-1] > 3 * 10**6
    todo = [(((1,0,0), (0,1,0), (0,0,1)), 1)]
    counts = [0, 0, 0, 0]
    max_d = 0
    while todo:
        vertices, d = todo.pop()
        max_d = max(d, max_d)
        if any(min(v[i] for v in vertices) * 40 >= 39*d for i in range(3)):
            counts[0] += 1
            continue
        upper_num, upper_den = simplex_entropy_cap(vertices, d)
        index = select_profile(capacities, upper_num, upper_den, d)
        law = fourier_certificate(vertices, d, profiles[index][1])
        if law:
            counts[law] += 1
            continue
        assert d < 8192, (d, vertices, index)
        todo.extend((small, 2*d) for small in bisect_edges(vertices))
    print(f"Certified simplex triangles (sparse, first, doubled, both): {counts}")
    print(f"Largest simplex denominator: {max_d}; exp(8J-h) >= 10001/10000.")


if __name__ == "__main__":
    main()
