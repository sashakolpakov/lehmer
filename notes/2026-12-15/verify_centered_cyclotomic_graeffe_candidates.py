# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Search large reciprocal factors of centered sums and differences of two cyclotomics."""

import argparse
from collections import Counter
from functools import cache
from math import comb, gcd

from flint import fmpz, fmpz_poly, nmod_mat, nmod_poly


X = fmpz_poly([0, 1])
LEHMER = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
WIDTHS = (512, 1024, 2048)


def totients(bound):
    phi = list(range(bound + 1))
    for p in range(2, bound + 1):
        if phi[p] == p:
            for n in range(p, bound + 1, p):
                phi[n] -= phi[n] // p
    return phi


@cache
def lift_basis(half_degree):
    """X^h (X+X^{-1})^j for 0 <= j <= h."""
    basis = []
    for j in range(half_degree + 1):
        coeff = [0] * (half_degree + j + 1)
        for k in range(j + 1):
            coeff[half_degree - j + 2*k] = comb(j, k)
        basis.append(fmpz_poly(coeff))
    return basis


def lift(trace):
    return sum((c*b for c, b in zip(trace, lift_basis(trace.degree())) if c),
               fmpz_poly([]))


def cyclotomic_traces(max_degree):
    # phi(j)^2/j is multiplicative. Its local factors are >= 1 at odd
    # prime powers, and >= 1/2 at powers of two. No larger j can occur.
    phi = totients(2*max_degree**2)
    chebyshev = [fmpz_poly([2]), X]
    while len(chebyshev) <= max_degree // 2:
        chebyshev.append(X*chebyshev[-1] - chebyshev[-2])
    traces = {}
    for order in range(3, len(phi)):
        if phi[order] > max_degree:
            continue
        f = fmpz_poly.cyclotomic(order)
        h = phi[order] // 2
        trace = sum((f[h+j]*chebyshev[j] for j in range(1, h+1) if f[h+j]),
                    fmpz_poly([f[h]]))
        assert lift(trace) == f
        traces[order] = trace
    return traces


def graeffe(f):
    coeff = list(f)
    even, odd = fmpz_poly(coeff[::2]), fmpz_poly(coeff[1::2])
    return (-1)**f.degree() * (even*even - (odd*odd).left_shift(1))


def benchmark():
    target = {}
    f = LEHMER
    width = 1
    while width < max(WIDTHS):
        width *= 2
        f = graeffe(f)
        if width in WIDTHS:
            target[width] = int(sum(abs(c) for c in f)) << LEHMER.degree()
    return target


@cache
def norm_threshold(score, degree, exponent):
    # If L_q exceeds this threshold, 2^d (L_q/2^d)^exponent > score.
    return int(fmpz(score << (degree*(exponent-1))).root(exponent))


@cache
def measure_threshold(degree, width):
    return ((1 << degree)*11763**width) // 10000**width


@cache
def torsion_test_rank(trace_coefficients):
    """A full rank certifies that all positive powers separate the roots."""
    f = lift(fmpz_poly(list(trace_coefficients)))
    if f.factor()[1] != [(f, 1)]:
        return 0
    return power_separation_rank(f)


def power_separation_rank(f):
    """Assume f is monic and irreducible. Full rank certifies power stability."""
    d = f.degree()
    # A root-of-unity quotient has at most d(d-1) conjugates. Consequently
    # its order divides the product of the prime powers computed here.
    bound = d*(d-1)
    phi = totients(bound + 1)
    exponent = 1
    for prime in range(2, bound + 2):
        if phi[prime] != prime-1:
            continue
        prime_power = prime
        while prime_power*(prime-1) <= bound:
            prime_power *= prime
        exponent *= prime_power
    p = 1000000007
    modulus = nmod_poly(list(map(int, f)), p)
    node = nmod_poly([0, 1], p).pow_mod(exponent, modulus)
    power = nmod_poly([1], p)
    rows = []
    for _ in range(d):
        rows.append([int(power[j]) for j in range(d)])
        power = (power*node) % modulus
    return nmod_mat(rows, p).rank()


def search(max_degree):
    traces = cyclotomic_traces(max_degree)
    seen = set()
    counts = Counter()
    best = {}
    target = benchmark()
    worst_certificate_width = 0
    for a, large in traces.items():
        if large.degree() < 28:
            continue
        for b, small in traces.items():
            if small.degree() >= large.degree():
                continue
            for sign in (-1, 1):
                counts['hosts'] += 1
                for trace, _ in (large + sign*small).factor()[1]:
                    if trace.degree() < 28:
                        continue
                    counts['large factor occurrences'] += 1
                    coeff = tuple(map(int, trace))
                    reflected = tuple((-1)**(trace.degree()-j)*c
                                      for j, c in enumerate(coeff))
                    key = min(coeff, reflected)
                    if key in seen:
                        continue
                    seen.add(key)
                    f = lift(trace)
                    if f.is_cyclotomic():
                        counts['cyclotomic lifts'] += 1
                        continue
                    if gcd(*(j for j, c in enumerate(f) if c)) > 1:
                        counts['power substitutions'] += 1
                        continue
                    # A split lift of an irreducible trace is a pair of
                    # nonreciprocal factors. Keeping it enlarges the search.
                    counts['tested lifts'] += 1
                    degree = f.degree()
                    active = set(WIDTHS)
                    q = 1
                    ff = f
                    certified = False
                    while active or not certified:
                        q *= 2
                        ff = graeffe(ff)
                        norm = int(sum(abs(c) for c in ff))
                        if not certified and norm > measure_threshold(degree, q):
                            certified = True
                            worst_certificate_width = max(worst_certificate_width, q)
                        for w in tuple(active):
                            if w in best and q < w:
                                if norm > norm_threshold(best[w][0], degree, w//q):
                                    active.remove(w)
                                    continue
                            if q == w:
                                score = norm << degree
                                if w not in best or score < best[w][0]:
                                    best[w] = (score, a, b, sign, degree, coeff)
                                active.remove(w)
                        if q == max(WIDTHS) and not certified:
                            raise ArithmeticError(f'Measure unresolved: {a}, {b}, {sign}, {coeff}')
    if max_degree == 102:
        assert counts == {'hosts': 27642, 'large factor occurrences': 22451,
                          'tested lifts': 9831, 'cyclotomic lifts': 28,
                          'power substitutions': 2403}
        assert worst_certificate_width == 1024
        for _, a, b, sign, degree, coeff in best.values():
            assert (a, b, sign, degree) == (128, 81, 1, 60)
            assert torsion_test_rank(coeff) == degree
        assert best[512][0] == 125699698163776811147726161627177944963774234471867767057078012309005139968
    print(dict(counts))
    print('Largest width needed to certify M > 11763/10000:', worst_certificate_width)
    for w, (score, a, b, sign, degree, coeff) in sorted(best.items()):
        assert score > target[w]
        print(f'width {w}: minimum {score} vs benchmark {target[w]}')
        print(f'orders {a},{b}, sign {sign:+d}, degree {degree}, trace {coeff}')
        print('Power-separation certificate rank:', torsion_test_rank(coeff))
    return counts, best


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-degree', type=int, default=102)
    search(parser.parse_args().max_degree)
