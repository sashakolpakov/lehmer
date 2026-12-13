"""Replay finite heat traces, Cayley cuts and an algebraic norm prefix."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import cos, exp, isclose, log, pi


def cube_collision(sites, p):
    counts = Counter({0: 1})
    for g in sites:
        counts.update({(x + g) % p: c for x, c in list(counts.items())})
    return Fraction(sum(c*c for c in counts.values()), 4**len(sites))


def spectral_heat(sites, p, t):
    return sum(exp(-t * sum(1-cos(2*pi*j*g/p) for g in sites))
               for j in range(p)) / p


def poisson_return(sites, p, t):
    n = len(sites)
    state = [1.0]+[0.0]*(p-1)
    poisson = exp(-t*n)
    total = mass = 0
    for jumps in range(150):
        total += poisson * state[0]
        mass += poisson
        state = [sum(state[(x+g) % p]+state[(x-g) % p] for g in sites)/(2*n)
                 for x in range(p)]
        poisson *= t*n/(jumps+1)
    assert abs(mass-1) < 2e-14
    return total


def check_graph(sites, p):
    n = len(sites)
    collision = cube_collision(sites, p)
    times = (0.5, 1.0, 2.0, 4.0)
    returns = []
    for t in times:
        actual = spectral_heat(sites, p, t)
        assert isclose(actual, poisson_return(sites, p, t), rel_tol=2e-13)
        assert float(collision)**(2*t) <= actual + 1e-13
        assert actual <= (1+exp(-2*t))**n * collision + 1e-13
        returns.append(actual)
    for mask in range(1, 1 << p):
        size = mask.bit_count()
        edges = sum(1 for x in range(p) if mask >> x & 1
                    for g in sites for step in (g, -g)
                    if not (mask >> ((x+step) % p) & 1))
        phi = Fraction(edges, 2*n*size)
        for t, heat in zip(times, returns):
            assert phi + 1e-12 >= -log(size*heat)/(t*n)
    return (1 << p) - 1


def low_modes(p, length, total_threshold):
    # Center by the first two traces of the Fibonacci recurrence. The true
    # character may wrap afterwards, while the lifted recurrence never wraps.
    roots = [a for a in range(p) if (a*a-a-1) % p == 0]
    assert len(roots) == 2
    assert 3*(total_threshold/8)**0.5 < 1
    radius_squared = total_threshold/(2*pi*pi)
    outer_factor = 1/(1-pi*pi*total_threshold/24)
    output = []
    for a in roots:
        sites = [pow(a, j, p) for j in range(length)]
        inner = actual = outer = 0
        for xi in range(1, p):
            centered = [((xi*g+p//2) % p)-p//2 for g in sites]
            lifted = centered[:2]
            while len(lifted) < length:
                lifted.append(lifted[-2]+lifted[-1])
            squared = sum(x*x for x in lifted)/(p*p)
            laplacian_sum = sum(1-cos(2*pi*x/p) for x in centered)
            if laplacian_sum <= total_threshold:
                assert centered == lifted
                actual += 1
            inner += squared <= radius_squared
            outer += squared <= radius_squared*outer_factor
        assert 0 < inner <= actual <= outer
        output.append((inner, actual, outer))
    return output


def native_prefix(p):
    # alpha^2 = alpha + 1. Test every bounded word and each reduction root.
    n = 6
    roots = [a for a in range(p) if (a*a-a-1) % p == 0]
    assert len(roots) == 2
    powers = [(1, 0)]
    for _ in range(1, n):
        x, y = powers[-1]
        powers.append((y, x+y))
    count = 0
    for coeffs in product(range(-1, 2), repeat=n):
        u, v = [sum(c*z[i] for c, z in zip(coeffs, powers)) for i in range(2)]
        norm = u*(u+v)-v*v
        assert abs(norm) < p
        for a in roots:
            assert ((u+v*a) % p == 0) == (u == v == 0)
        count += 1
    return count, len(roots)


if __name__ == "__main__":
    graphs = [(5, [1, 2, 4]), (7, [1, 2, 4, 1]), (11, [1, 4, 5, 9]),
              (13, [0, 1, 1, 10, 9])]
    cuts = sum(check_graph(sites, p) for p, sites in graphs)
    words, roots = native_prefix(1009)
    print(f"{len(graphs)} graphs, {4*len(graphs)} independent heat sums, {cuts} exact conductances")
    print(f"{words} signed prefix words at {roots} quadratic reduction roots modulo 1009")

    for p, expected in ((1009, (4, 4, 4)), (10039, (38, 40, 40))):
        counts = low_modes(p, 5, 0.12)
        assert counts == [expected, expected]
        print(f"Low-mode ellipsoid bounds at p={p}:", counts)
