"""Check the integral online presentation and shift arithmetic on small fields."""

from itertools import combinations, product
from math import gcd


def row_hermite(rows, width):
    """Canonical row Hermite basis, using integral elementary operations."""
    matrix = [list(row) for row in rows if any(row)]
    rank = 0
    for column in range(width):
        candidates = [i for i in range(rank, len(matrix)) if matrix[i][column]]
        if not candidates:
            continue
        first = candidates[0]
        matrix[rank], matrix[first] = matrix[first], matrix[rank]
        for i in range(rank + 1, len(matrix)):
            while matrix[i][column]:
                quotient = matrix[rank][column] // matrix[i][column]
                remainder = [a - quotient * b for a, b in zip(matrix[rank], matrix[i])]
                matrix[rank], matrix[i] = matrix[i], remainder
        if matrix[rank][column] < 0:
            matrix[rank] = [-a for a in matrix[rank]]
        for i in range(rank):
            quotient = matrix[i][column] // matrix[rank][column]
            matrix[i] = [a - quotient * b for a, b in zip(matrix[i], matrix[rank])]
        rank += 1
    return tuple(tuple(row) for row in matrix[:rank])


def online_relations(prime, x, last):
    representatives = {0: ()}
    basis = ()
    for j in range(last):
        following = {}
        rows = [row + (0,) for row in basis]
        for residue, prefix in representatives.items():
            for digit in range(3):
                target = (residue + digit * pow(x, j, prime)) % prime
                word = prefix + (digit,)
                if target in following:
                    rows.append(tuple(a - b for a, b in zip(word, following[target])))
                else:
                    following[target] = word
        basis = row_hermite(rows, j + 1)
        yield basis
        representatives = following


def reduced(word, q):
    coefficients = list(word)
    for i in reversed(range(len(q) - 1, len(word))):
        leading = coefficients[i]
        for j, value in enumerate(reversed(q)):
            coefficients[i - j] -= leading * value
    return tuple(coefficients[: len(q) - 1])


def determinant(rows):
    if not rows:
        return 1
    top, *rest = rows
    return sum(
        (-1) ** j * value * determinant([row[:j] + row[j + 1 :] for row in rest])
        for j, value in enumerate(top)
    )


def saturation_index(rows, width):
    index = 0
    for columns in combinations(range(width), len(rows)):
        minor = [[row[i] for i in columns] for row in rows]
        index = gcd(index, determinant(minor))
    return index


def valuation(number, prime):
    assert number > 0
    exponent = 0
    while number % prime == 0:
        number //= prime
        exponent += 1
    return exponent


def first_recurrence(prime, x):
    for degree in range(1, prime.bit_length() + 1):
        for prefix in product(range(-1, 2), repeat=degree):
            word = prefix + (1,)
            if word[0] and sum(a * pow(x, i, prime) for i, a in enumerate(word)) % prime == 0:
                return word
    raise AssertionError("Ternary pigeonhole recurrence missing")


def rational_shift_closure(rows, q):
    width = len(q) - 1
    initial_rank = len(rows)
    lag = 0
    while True:
        shifts = [reduced((0,) + row, q) for row in rows]
        following = row_hermite([*rows, *shifts], width)
        if len(following) == len(rows):
            assert lag <= len(rows) - initial_rank
            return lag, rows
        rows = following
        lag += 1


def check_flag(prime, x, q, last):
    r = len(q) - 1
    previous = ()
    pivots = []
    loss = 0
    comparisons = 0
    profiles = []
    for n, native in enumerate(online_relations(prime, x, last), 1):
        if n <= r:
            continue
        current = row_hermite((reduced(row, q) for row in native), r)
        shifted = [reduced((0,) + row, q) for row in previous]
        assert row_hermite(current + tuple(shifted), r) == current
        if len(current) == len(previous):
            old_index = saturation_index(previous, r)
            new_index = saturation_index(current, r)
            assert old_index % new_index == 0
            loss += valuation(old_index // new_index, prime)
            comparisons += 1
        else:
            for row in native:
                candidate = reduced(row, q)
                if len(row_hermite(pivots + [candidate], r)) > len(pivots):
                    pivots.append(candidate)
        previous = current
        profiles.append(current)
    for i, rows in enumerate(profiles):
        lag, closure = rational_shift_closure(rows, q)
        if i + lag < len(profiles):
            following = profiles[i + lag]
            assert len(row_hermite([*following, *closure], r)) == len(following)
    pivot_basis = row_hermite(pivots, r)
    assert loss <= valuation(saturation_index(pivot_basis, r), prime)
    return comparisons


def main():
    fields = (3, 5, 7, 11, 13, 17, 19)
    cases = plateaux = filled_cycles = 0
    for prime in fields:
        for x in range(1, prime):
            ternary_support = {0}
            for n, online in enumerate(online_relations(prime, x, 5), 1):
                powers = [pow(x, j, prime) for j in range(n)]
                direct = (w for w in product(range(-2, 3), repeat=n)
                          if sum(a * b for a, b in zip(w, powers)) % prime == 0)
                assert online == row_hermite(direct, n)
                step = powers[-1]
                covered = ternary_support | {(s + step) % prime for s in ternary_support}
                if len(covered) == prime:
                    assert len(online) == n and saturation_index(online, n) == prime
                    filled_cycles += 1
                ternary_support = covered | {(s + 2 * step) % prime for s in ternary_support}
                cases += 1
            plateaux += check_flag(prime, x, first_recurrence(prime, x), 7)

    q = (-2, 0, 1)
    profiles = []
    for n, native in enumerate(online_relations(23, 5, 8), 1):
        if n >= 3:
            profiles.append(row_hermite((reduced(row, q) for row in native), 2))
    assert profiles[0] == ((5, -1),)
    assert rational_shift_closure(profiles[0], q)[0] == 1
    assert all(basis == ((1, 9), (0, 23)) for basis in profiles[1:])
    assert 373 % 23 == 5 and (373 * 373 - 2) % 529 == 0
    assert valuation(373 - 5, 23) == 1
    # Q = X^2 - 2 has measure 2. The two-digit criterion applies at width four.
    assert (2 * 4) ** 2 * 2 ** (4 - 1) < 23 ** 2
    print(f"{cases} complete quinary lattices agree with their streaming presentations")
    print(f"{plateaux} equal-rank comparisons across {sum(p - 1 for p in fields)} flags")
    print(f"{filled_cycles} covered additive cycles give the full integral quotient of order p")
    print("p=23, x=5: additive line at n=3, ideal of index 23 and one Hensel digit from n=4")


if __name__ == "__main__":
    main()
