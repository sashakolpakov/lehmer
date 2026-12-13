#!/usr/bin/env python3
"""Exact checks of the binary subset-sum link and its one-half eigenspace."""

import argparse
from itertools import permutations, product
from math import gcd, isqrt


def rational_rank(rows):
    """Integral row elimination, reducing each intermediate row to primitive form."""
    pivots = {}
    for original in rows:
        row = list(original)
        for column in range(len(row)):
            if row[column] == 0:
                continue
            if column not in pivots:
                pivots[column] = row
                break
            pivot = pivots[column]
            a, b = pivot[column], row[column]
            row = [a * x - b * y for x, y in zip(row, pivot)]
            content = gcd(*row)
            if content > 1:
                row = [x // content for x in row]
    return len(pivots)


def positive_semidefinite_nullity(matrix):
    """Prove positive semidefiniteness by fraction-free symmetric elimination."""
    work = [row.copy() for row in matrix]
    previous_pivot = 1
    nullity = 0
    for i in range(len(work)):
        pivot = work[i][i]
        assert pivot >= 0, "negative Schur diagonal"
        if pivot == 0:
            assert all(x == 0 for x in work[i][i:]), "indefinite zero pivot"
            nullity += 1
            continue
        for j in range(i + 1, len(work)):
            for k in range(j, len(work)):
                numerator = pivot * work[j][k] - work[j][i] * work[i][k]
                value, remainder = divmod(numerator, previous_pivot)
                assert remainder == 0, "inexact Bareiss division"
                work[j][k] = work[k][j] = value
        previous_pivot = pivot
    return nullity


def bezout(a, b):
    """Return positive gcd and signed Bezout coefficients."""
    r, s, t = a, 1, 0
    u, v, w = b, 0, 1
    while u:
        q = r // u
        r, u = u, r - q * u
        s, v = v, s - q * v
        t, w = w, t - q * w
    return (r, s, t) if r > 0 else (-r, -s, -t)


def saturated_kernel(rows, n):
    """Maintain an integer basis in columns, intersecting one exact kernel at a time."""
    basis = [[int(i == j) for i in range(n)] for j in range(n)]
    for row in rows:
        values = [sum(a * b for a, b in zip(row, col)) for col in basis]
        if not any(values):
            continue
        for j in range(1, len(basis)):
            a, b = values[0], values[j]
            if b == 0:
                continue
            g, s, t = bezout(a, b)
            first, next_col = basis[0], basis[j]
            basis[0] = [s * u + t * v for u, v in zip(first, next_col)]
            basis[j] = [-(b // g) * u + (a // g) * v
                        for u, v in zip(first, next_col)]
            values[0], values[j] = g, 0
        # The preceding two-column changes have determinant one, and only
        # the first coordinate in this integer basis now has a nonzero row.
        basis = basis[1:]
        if not basis:
            break
    return basis


def modular_rank(rows, prime):
    pivots = {}
    for row in rows:
        row = [c % prime for c in row]
        for j in range(len(row)):
            if row[j] == 0:
                continue
            if j not in pivots:
                inv = pow(row[j], -1, prime)
                pivots[j] = [(inv * c) % prime for c in row]
                break
            row = [(a - row[j] * b) % prime for a, b in zip(row, pivots[j])]
    return len(pivots)


def reflected_link(base, prime):
    directions = sorted({(a - b) % prime for a in base for b in base if a != b})
    index = {direction: i for i, direction in enumerate(directions)}
    adjacency = [[0] * len(directions) for _ in directions]
    for a, b, c in permutations(base, 3):
        for sign in (1, -1):
            s, t = sign * (b - a) % prime, sign * (c - a) % prime
            adjacency[index[s]][index[t]] += 1
    degree = [sum(row) for row in adjacency]
    assert all(degree)
    assert all(adjacency[i][j] == adjacency[j][i]
               for i in range(len(degree)) for j in range(len(degree)))
    assert sum(degree) == 2 * len(base) * (len(base) - 1) * (len(base) - 2)
    return adjacency, degree


def quinary_rows(prime, powers):
    return [word for word in product(range(-2, 3), repeat=len(powers))
            if sum(a * b for a, b in zip(word, powers)) % prime == 0]


def compact_return_rows(prime, powers):
    """Generate the integral return lattice using one prefix per viable state."""
    n = len(powers)
    digits = range(-2, 3)
    # finish[j] contains the residues that can reach zero using sites j,...,n-1.
    finish = [None] * n + [{0}]
    for j in reversed(range(n)):
        after = finish[j + 1]
        if len(after) == prime:
            finish[j] = after
        else:
            finish[j] = {(s - a * powers[j]) % prime for s in after for a in digits}

    prefixes = {0: ()}
    for j, power in enumerate(powers):
        next_prefixes = {}
        for state, prefix in prefixes.items():
            for digit in digits:
                target = (state + digit * power) % prime
                if target not in finish[j + 1]:
                    continue
                path = prefix + (digit,)
                if target not in next_prefixes:
                    next_prefixes[target] = path
                    continue
                # The two prefixes have a common suffix to zero, so their
                # difference is an integral difference of complete returns.
                anchor = next_prefixes[target]
                yield tuple(a - b for a, b in zip(path, anchor)) + (0,) * (n - j - 1)
        prefixes = next_prefixes
    # Summing the edge differences along any return telescopes to the
    # return minus this final anchor.
    yield prefixes[0]


def compact_solution(prime, powers):
    basis = saturated_kernel(compact_return_rows(prime, powers), len(powers))
    corank = len(basis)
    return corank, modular_rank([*basis, powers], prime) == corank


def check_instance(prime, x, n):
    powers = [pow(x, i, prime) for i in range(n)]
    base = {sum(a * b for a, b in zip(word, powers)) % prime
            for word in product((0, 1), repeat=n)}
    rows = quinary_rows(prime, powers)
    corank = n - rational_rank(rows)
    basis = saturated_kernel(rows, n)
    assert len(basis) == modular_rank(basis, prime) == corank
    assert all(sum(a * b for a, b in zip(row, v)) == 0 for row in rows for v in basis)
    canonical_lift = modular_rank([*basis, powers], prime) == corank
    assert compact_solution(prime, powers) == (corank, canonical_lift)
    # Independent direct search on these fixtures. The saturation test above
    # decides membership without any bound on the size of an integral lift.
    centered_powers = [(a + prime // 2) % prime - prime // 2 for a in powers]
    direct_lift = False
    for z in product((0, 1, -1, 2, -2), repeat=n):
        v = [a + prime * b for a, b in zip(centered_powers, z)]
        if all(sum(a * b for a, b in zip(row, v)) == 0 for row in rows):
            direct_lift = True
            break
    assert direct_lift == canonical_lift
    adjacency, degree = reflected_link(base, prime)
    size, total = len(degree), sum(degree)
    form = [[(degree[i] if i == j else 0) - 2 * adjacency[i][j]
             for j in range(size)] for i in range(size)]
    assert size - rational_rank(form) == corank, (prime, x, n, corank)

    # The added rank-one form removes the negative constant direction, and
    # vanishes on functions with degree-weighted mean zero.
    centered = [[total * form[i][j] + degree[i] * degree[j]
                 for j in range(size)] for i in range(size)]
    assert all(sum(row) == 0 for row in centered)
    assert positive_semidefinite_nullity(centered) == corank + 1
    return len(base), size, len(rows), corank, canonical_lift


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int, help="prime modulus for one compact calculation")
    parser.add_argument("--multiplier", type=int, help="nonzero multiplier modulo the prime")
    parser.add_argument("--length", type=int, help="number of consecutive powers starting at 1")
    args = parser.parse_args()
    if any(value is not None for value in vars(args).values()):
        if None in (args.prime, args.multiplier, args.length):
            parser.error("supply --prime, --multiplier, and --length together")
        p = args.prime
        if p < 2 or any(p % d == 0 for d in range(2, isqrt(p) + 1)):
            parser.error("--prime must be prime")
        x = args.multiplier % p
        if not x or args.length < 1:
            parser.error("use a nonzero multiplier modulo p and a positive length")
        powers = [pow(x, j, p) for j in range(args.length)]
        corank, lift = compact_solution(p, powers)
        print(f"p={p} x={x} n={args.length} real_corank={corank} canonical_lift={lift}")
        return

    count = deficient = 0
    for prime in (3, 5, 7, 11, 13, 17):
        for x in range(1, prime):
            for n in (2, 3, 4):
                result = check_instance(prime, x, n)
                deficient += result[3] != 0
                count += 1

    # These are both primitive multipliers. The strict link is a proper
    # subset of the nonzero directions even though every binary sum differs.
    assert len({pow(8, j, 83) for j in range(82)}) == 82
    strict = check_instance(83, 8, 4)
    assert strict == (16, 62, 9, 0, False)
    assert len({pow(2, j, 59) for j in range(58)}) == 58
    deficient_fiber = check_instance(59, 2, 3)
    assert deficient_fiber[3:] == (1, True)
    rows = quinary_rows(59, [1, 2, 4])
    assert (-2, 1, 0) in rows
    assert all(a + 2 * b + 4 * c == 0 for a, b, c in rows)
    # The displayed linear polynomial divides every quinary row, giving
    # gcd X-2. A different half-mode has no algebraic common root at all.
    coprime_fiber = check_instance(23, 5, 3)
    assert len({pow(5, j, 23) for j in range(22)}) == 22
    assert coprime_fiber[3:] == (1, True)
    polynomials = quinary_rows(23, [1, 5, 2])
    f, g = (1, -1, 2), (2, 0, -1)
    assert set(polynomials) == {f, g, (0, 0, 0),
                                tuple(-a for a in f), tuple(-a for a in g)}
    assert tuple(a + 2 * b for a, b in zip(f, g)) == (5, -1, 0)
    assert sum(a * 5**i for i, a in enumerate(g)) == -23
    # Lehmer's polynomial at 3 equals 163 * 463. Check the first cutoff
    # against the original rows without constructing the link.
    lehmer = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    assert sum(c * 3**i for i, c in enumerate(lehmer)) == 163 * 463
    assert len({pow(3, i, 163) for i in range(162)}) == 162
    for n, expected in enumerate((1, 2, 3, 4, 1, 0), start=1):
        powers = [pow(3, i, 163) for i in range(n)]
        assert compact_solution(163, powers) == (expected, n < 6)
        basis = saturated_kernel(quinary_rows(163, powers), n)
        assert len(basis) == expected
        assert (modular_rank([*basis, powers], 163) == expected) == (n < 6)
    print(f"{count} exhaustive cases: {deficient} with eigenvalue one-half, "
          f"{count - deficient} strictly above one-half")
    print(f"High-order fixtures (base size, directions, quinary rows, corank, lift): "
          f"{strict}, {deficient_fiber}, {coprime_fiber}")
    print("Lehmer root x=3 modulo 163: first full rank and first failed lift at n=6")


if __name__ == "__main__":
    main()
