"""Certify three infinite binary subcodes at a degree-thirty reciprocal unit."""

from flint import acb, acb_mat, arb, ctx, fmpz_poly


def unresolved_prefixes(roots, gaps, start, depth):
    period = sum(gaps)
    bounds = []
    for phase in range(len(gaps)):
        cumulative = 0
        offsets = []
        for step in range(len(gaps)):
            cumulative += gaps[(phase + step) % len(gaps)]
            offsets.append(cumulative)
        bounds.append([
            sum(abs(z) ** -h for h in offsets) / (1 - abs(z) ** -period)
            for z in roots
        ])

    states = [tuple(acb(1) for _ in roots)]
    counts = []
    for step in range(depth):
        phase = (start + step) % len(gaps)
        factors = [z ** gaps[phase] for z in roots]
        cutoff = bounds[(phase + 1) % len(gaps)]
        remaining = []
        for point in states:
            for digit in (-1, 0, 1):
                child = tuple(z * v + digit for z, v in zip(factors, point))
                if any(abs(v) > cap for cap, v in zip(cutoff, child)):
                    continue
                assert any(abs(v) > 0 for v in child)
                remaining.append(child)
        counts.append(len(remaining))
        states = remaining
        if not states:
            break
    assert not states
    return counts


def main():
    ctx.prec = 144
    polynomial = fmpz_poly([1] + [0] * 13 + [-1, -1, -1] + [0] * 13 + [1])
    unit, factors = polynomial.factor()
    assert unit == 1 and factors == [(polynomial, 1)]

    roots = [root for root, multiplicity in polynomial.complex_roots() if multiplicity == 1]
    assert len(roots) == 30
    positive_index, = [i for i, z in enumerate(roots) if z.imag == 0 and z.real > 1]
    positive = roots[positive_index]
    assert all(abs(z) < positive.real for i, z in enumerate(roots) if i != positive_index)
    assert positive.real**15 < 3

    expanding = [z for z in roots if z.imag >= 0 and abs(z) > arb(101) / 100]
    assert len(expanding) == 3 and sum(z.imag == 0 for z in expanding) == 1
    first_complex, = [z for z in expanding if z.imag > 0 and z.imag < arb(1) / 2]
    places = [positive, first_complex, first_complex.conjugate()]
    matrix = acb_mat([[z**j for j in (0, 5, 10)] for z in places])
    contraction = acb_mat(
        [[z**-15 if row == col else 0 for col in range(3)] for row, z in enumerate(places)]
    )
    action = matrix.inv() * contraction * matrix
    row_sums = [sum(abs(action[i, j]) for j in range(3)) for i in range(3)]
    assert all(value < arb(441) / 1000 for value in row_sums)
    print("Degree 30, unique positive house, house^15 < 3")
    print("One-block row sums for every fifth bit:", [float(v) for v in row_sums])

    counts = unresolved_prefixes(expanding, [4], 0, 12)
    assert counts == [3, 8, 17, 23, 28, 32, 32, 25, 16, 6, 2, 0]
    print("Unresolved prefixes for every fourth bit:", counts)
    depths = [len(unresolved_prefixes(expanding, [3, 4, 4], j, 20)) for j in range(3)]
    assert depths == [20, 17, 18]
    print("Elimination depths for residues 0, 3 and 7 modulo 11:", depths)

    measure = arb(1)
    for z in roots:
        measure *= abs(z).max(arb(1))
    assert measure < arb(4) / 3
    prime = 427 * 2**512 + 1
    mark = int(
        "816297648195726376939665311835312732183613693298964855012333049523966987"
        "090156084673177626684180743665652444371303510707905950771498173752069795237632539683"
    )
    # Proth primality and the two-part of the multiplicative order.
    assert 427 % 2 == 1 and 427 < 2**512
    assert pow(3, (prime - 1) // 2, prime) == prime - 1
    assert (pow(mark, 30, prime) - sum(pow(mark, j, prime) for j in (14, 15, 16)) + 1) % prime == 0
    assert pow(mark, 427 * 2**260, prime) != 1
    width = prime.bit_length() - 1
    assert width == 520 and width**30 * 4**(width - 1) < prime * 3**(width - 1)
    assert len(range(0, width, 4)) == 130
    free_sites = sum(i % 11 in (0, 3, 7) for i in range(width))
    assert free_sites == 142
    print("Exact finite transfer at width", width, "with", free_sites, "independent positions.")


if __name__ == "__main__":
    main()
