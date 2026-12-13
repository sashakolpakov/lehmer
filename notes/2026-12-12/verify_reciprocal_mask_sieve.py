"""Exact checks of the reciprocal-mask sieve, mixing identity and divisor updates."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import isqrt, prod


def degree(f):
    return f.bit_length() - 1


def multiply(f, g):
    result = 0
    while g:
        if g & 1:
            result ^= f
        f <<= 1
        g >>= 1
    return result


def divide(f, g):
    assert g
    quotient = 0
    while degree(f) >= degree(g):
        shift = degree(f) - degree(g)
        quotient |= 1 << shift
        f ^= g << shift
    return quotient, f


def gcd(f, g):
    while g:
        f, g = g, divide(f, g)[1]
    return f


def lcm(f, g):
    return multiply(divide(f, gcd(f, g))[0], g)


def reverse(f):
    return int(format(f, "b")[::-1], 2)


def reciprocal_part(word):
    assert word
    stripped = word // (word & -word)
    return gcd(stripped, reverse(stripped))


def walsh(values):
    values = list(values)
    half = 1
    while half < len(values):
        for i in range(0, len(values), 2 * half):
            for j in range(i, i + half):
                a, b = values[j], values[j + half]
                values[j], values[j + half] = a + b, a - b
        half *= 2
    return values


def passes_recurrence(a, q, n):
    return all((a & (q << i)).bit_count() % 2 == 0 for i in range(n - degree(q)))


def check_spectrum(n, family, coprime):
    size = 2**n
    assert all(f == reverse(f) and f & 1 and degree(f) > 0 for f in family)
    assert all(gcd(f, g) == 1 for f, g in combinations(family, 2)) == coprime
    allowed = [int(all(divide(w, f)[1] for f in family)) for w in range(size)]
    spectrum = walsh(allowed)
    assert spectrum[0] == sum(allowed) > 0 and not allowed[0]

    # LCM inclusion-exclusion stays exact in the overlapping case too.
    terms = [(1, 1, ())]
    for f in family:
        terms += [(lcm(q, f), -sign, members + (f,)) for q, sign, members in terms]
    short = [(q, sign) for q, sign, _ in terms if degree(q) < n]
    zero_correction = -sum(sign for _, sign in short)
    uniform_mass = Fraction(1, size)
    for a, observed in enumerate(spectrum):
        predicted = zero_correction + sum(
            sign * 2 ** (n - degree(q)) for q, sign in short if passes_recurrence(a, q, n)
        )
        assert predicted == observed
    g_infty = prod(1 - Fraction(1, 2 ** degree(f)) for f in family)
    if not coprime:
        assert max(degree(q) for q, _, _ in terms) <= n
        assert spectrum[0] * uniform_mass != g_infty
        return allowed, spectrum

    tail = sum(Fraction(1, 2 ** degree(q)) for q, _, _ in terms if 2 * degree(q) > n)
    long_terms = sum(Fraction(1, 2 ** degree(q)) for q, _, _ in terms if degree(q) >= n)
    assert abs(spectrum[0] * uniform_mass - g_infty) <= abs(zero_correction) * uniform_mass + long_terms
    exact_crt = max(degree(q) for q, _, _ in terms) <= n
    for a in range(1, size):
        eligible = [q for q, _ in short if 2 * degree(q) <= n and passes_recurrence(a, q, n)]
        if eligible:
            q0 = min(eligible, key=degree)
            # Search the minimal annihilator, allowing nonreciprocal factors of q0.
            f = next(
                u for u in range(1, q0 + 1)
                if divide(q0, u)[1] == 0 and passes_recurrence(a, u, n)
            )
            for q, _, _ in terms:
                if degree(q) <= n - degree(f):
                    assert passes_recurrence(a, q, n) == (divide(q, f)[1] == 0)
            necessary = [u for u in family if gcd(f, u) != 1]
            model = prod(Fraction(-1, 2 ** degree(u) - 1) for u in necessary)
        else:
            model = 0
        assert abs(spectrum[a] * uniform_mass - g_infty * model) <= abs(zero_correction) * uniform_mass + 2 * tail

        if exact_crt:
            witnesses = [(q, factors) for q, _, factors in terms if passes_recurrence(a, q, n)]
            exact = 0
            if witnesses:
                _, factors = min(witnesses, key=lambda item: degree(item[0]))
                exact = prod(Fraction(-1, 2 ** degree(u) - 1) for u in factors)
            assert Fraction(spectrum[a], spectrum[0]) == exact
    d_star = min(map(degree, family))
    if d_star <= n:
        assert Fraction(min(spectrum[1:]), spectrum[0]) <= Fraction(-1, 2**d_star - 1)
    else:
        assert spectrum == [size - 1] + [-1] * (size - 1)
    return allowed, spectrum


def check_mixing(n, p, x, allowed, spectrum):
    size = 2**n
    powers = [pow(x, i, p) for i in range(n)]
    colors = [sum(a for i, a in enumerate(powers) if w >> i & 1) % p for w in range(size)]
    weights = [sum(color == colors[u ^ w] for u, color in enumerate(colors)) for w in range(size)]
    col_mass = sum(weights)
    allowed_collisions = sum(v * count for v, count in zip(allowed, weights))
    all_edge = size * sum(allowed)
    rho = Fraction(col_mass, size**2)
    b = Fraction(allowed_collisions, all_edge)
    assert b >= rho + (1 - rho) * Fraction(min(spectrum[1:]), spectrum[0])

    color_squares = [0] * size
    for c in set(colors):
        for a, coefficient in enumerate(walsh([int(v == c) for v in colors])):
            color_squares[a] += coefficient**2
    assert color_squares[0] == col_mass
    assert sum(c * e for c, e in zip(color_squares, spectrum)) == size * allowed_collisions
    assert 1 - b * Fraction(spectrum[0], size) / rho == Fraction(col_mass - allowed_collisions, col_mass)

    # A binomial thinning of every power yields digit counts 1,6,1 with total 8.
    thinned = [1] + [0] * (p - 1)
    for a in powers:
        thinned = [6 * v + thinned[(i - a) % p] + thinned[(i + a) % p] for i, v in enumerate(thinned)]
    keep = Fraction(col_mass - size, size**2)
    assert keep > 0
    weights[0] = 0
    density_cost = 1 / keep
    square_cost = (Fraction(thinned[0], 8**n) / keep) ** 2
    check_mask_law(n, weights, density_cost, square_cost)

    # One reference word in a specified endpoint fiber.
    target = Counter(colors).most_common(1)[0][0]
    fiber = [i for i, c in enumerate(colors) if c == target]
    reference = fiber[0]
    fixed = [0] * size
    for w in fiber[1:]:
        fixed[reference ^ w] = 1
    check_mask_law(n, fixed, Fraction(size, len(fiber) - 1), None)


def check_mask_law(n, weights, density_cost, square_cost):
    size = 2**n
    total = sum(weights)
    # Among all uniform-measure events of each cardinality, the top atoms maximize nu.
    mass = 0
    for cardinality, w in enumerate(sorted(weights, reverse=True), 1):
        mass += w
        nu = Fraction(mass, total)
        uniform = Fraction(cardinality, size)
        assert nu <= density_cost * uniform
        if square_cost is not None:
            assert nu**2 <= square_cost * uniform

    host = Counter()
    for w in range(1, size):
        if weights[w]:
            host[reciprocal_part(w)] += weights[w]
    states = host.copy()
    for h in range(1, n):
        observed = Fraction(sum(w for r, w in host.items() if degree(r) >= h), total)
        uniform_bound = sum(Fraction(2 ** (j // 2), 2**j) for j in range(h, n))
        assert observed <= density_cost * uniform_bound
        if square_cost is not None:
            assert observed**2 <= square_cost * uniform_bound
    for draws in range(2, 7):
        next_states = Counter()
        for prev, count in states.items():
            updates = Counter()
            for new, weight in host.items():
                updates[gcd(prev, new)] += weight
            r = degree(prev)
            for h in range(1, r + 1):
                probability = Fraction(sum(w for f, w in updates.items() if degree(f) >= h), total)
                # This unsimplified geometric upper bound is the count used in (7).
                bound = sum(Fraction(2 ** (u // 2), 2 ** (r - u)) for u in range(r - h + 1))
                assert probability <= density_cost * bound
                if square_cost is not None:
                    assert probability**2 <= square_cost * bound
            for new, weight in updates.items():
                next_states[new] += count * weight
        assert sum(next_states.values()) == total**draws
        # The entire k-draw terminal law must independently give the product of
        # one-draw divisibility probabilities, even for nonsquarefree divisors.
        test_factors = {
            f for r in host for f in range(1, r + 1, 2)
            if reverse(f) == f and not divide(r, f)[1]
        }
        for f in test_factors:
            first = sum(w for r, w in host.items() if not divide(r, f)[1])
            final = sum(w for r, w in next_states.items() if not divide(r, f)[1])
            assert final == first**draws
        states = next_states


def check_large_tail():
    # A distribution on actual 522-bit masks with just two reciprocal-divisor states.
    # Use every irreducible of degree 521 and also (T+1)^174 times every
    # irreducible of degree 347. Neither odd prime degree admits a self-reciprocal
    # irreducible: reversal acts as an involution on the Frobenius orbit.
    large, small = 521, 347
    assert all(all(m % p for p in range(2, isqrt(m) + 1)) for m in (large, small))
    main_count = (2**large - 2) // large
    special_count = (2**small - 2) // small
    support = main_count + special_count
    assert 2 ** (large + 1) < 2**11 * support
    # Uniform on this support gives L<11 in (6), gamma=1. For t=144 the
    # threshold in (5) is between 0 and 166; its tail is exactly the probability
    # of seeing only the special state of degree 174, including multiplicities.
    t = 144
    assert 2 * 11 + t < large - small
    # The two geometric sums before (7) allow C2=4 in the moment proof.
    # At 0<=z<=1/16, 1+4*z/(1/4-z) <= exp(64*z/3). Geometric iteration
    # gives C0 <= exp(2) < 8, so this test has a nonvacuous rational RHS.
    bound = Fraction(8, 2 ** (t // 16))
    for k in range(1, 7):
        probability = Fraction(special_count, support) ** k
        assert 0 < probability < bound < 1


def main():
    a, b, f = 0b11, 0b111, 0b1011
    fr = reverse(f)
    pair = multiply(f, fr)
    a2, b2 = multiply(a, a), multiply(b, b)
    assert gcd(f, fr) == 1
    first = multiply(multiply(a2, b2), multiply(pair, f)) << 3
    second = multiply(multiply(a2, b), multiply(pair, fr)) << 1
    expected = multiply(multiply(a2, b), pair)
    assert gcd(reciprocal_part(first), reciprocal_part(second)) == expected

    for n, family, coprime in (
        (8, (a, b, pair), True),                 # Total degree overshoots the window.
        (10, (a, b, pair), True),                # Every CRT class occurs.
        (9, (multiply(a2, a), b2), True),        # Repeated factors within family members.
        (7, (multiply(a2, b), pair), True),       # Composite coprime members.
        (5, (pair,), True),                      # Every forbidden degree exceeds the width.
        (8, (a2, multiply(a, b)), False),        # Overlap through the linear prime a.
        (10, (multiply(a2, b), multiply(a2, pair)), False),  # Shared square of a.
    ):
        check_spectrum(n, family, coprime)
    for p, x in ((67, 2), (67, 6), (131, 21), (257, 16)):
        n = p.bit_length()
        allowed, spectrum = check_spectrum(n, (a2, b, pair), True)
        check_mixing(n, p, x, allowed, spectrum)
    check_large_tail()
    print("Passed exact reciprocal sieve spectra, overlapping-prime exclusions, and four prime-field mixing checks")
    print("Checked (6) on all event sizes and (7) on all reachable GCD states for both sampling laws through six draws")
    print("Checked a positive tail in (5) with an upper bound of 1/64 on 522-bit masks through six draws")


if __name__ == "__main__":
    main()
