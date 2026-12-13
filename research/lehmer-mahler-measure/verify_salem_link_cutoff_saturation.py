#!/usr/bin/env python3
"""Check the p-primary transition for a reduction of Lehmer's polynomial."""

from collections import defaultdict
from math import isqrt

from verify_binary_subset_sum_link_half_eigenspace import modular_rank, rational_rank


PRIME = 30_000_023
ROOT = 15_166_575
POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
DEGREE = len(POLYNOMIAL) - 1


def half_words(start, stop):
    """Generate pairs (residue, base-five encoding of the coefficient list)."""
    words = [(0, 0)]
    for j in range(start, stop):
        power = pow(ROOT, j, PRIME)
        words = [((residue + digit * power) % PRIME, 5 * code + digit + 2)
                 for residue, code in words for digit in range(-2, 3)]
    return words


def decode(code, width):
    digits = [0] * width
    for i in reversed(range(width)):
        code, remainder = divmod(code, 5)
        digits[i] = remainder - 2
    return digits


def native_returns(n):
    middle = n // 2
    left = defaultdict(list)
    for residue, code in half_words(0, middle):
        left[residue].append(code)
    rows = set()
    for residue, code in half_words(middle, n):
        for prefix in left.get(-residue % PRIME, ()):
            word = decode(prefix, middle) + decode(code, n - middle)
            for j in reversed(range(DEGREE, n)):
                for i, coefficient in enumerate(POLYNOMIAL[:-1]):
                    word[i + j - DEGREE] -= word[j] * coefficient
            row = tuple(word[:DEGREE])
            if any(row):
                rows.add(row)
    return sorted(rows)


def determinant_mod_prime_squared(rows):
    """Unit pivots suffice in the first d-1 columns after column swaps."""
    modulus = PRIME**2
    a = [list(row) for row in rows]
    determinant = 1
    for j in range(DEGREE - 1):
        pivot = next(((r, c) for r in range(j, DEGREE) for c in range(j, DEGREE)
                      if a[r][c] % PRIME), None)
        if pivot is None:
            return 0
        r, c = pivot
        if r != j:
            a[j], a[r] = a[r], a[j]
            determinant = -determinant
        if c != j:
            for row in a:
                row[j], row[c] = row[c], row[j]
            determinant = -determinant
        pivot_value = a[j][j] % modulus
        determinant = determinant * pivot_value % modulus
        inverse = pow(pivot_value, -1, modulus)
        for row in a[j + 1:]:
            multiplier = row[j] * inverse % modulus
            for col in range(j + 1, DEGREE):
                row[col] = (row[col] - multiplier * a[j][col]) % modulus
    return determinant * a[-1][-1] % modulus


def main():
    assert all(PRIME % q for q in range(2, isqrt(PRIME) + 1))
    assert sum(c * pow(ROOT, j, PRIME) for j, c in enumerate(POLYNOMIAL)) % PRIME == 0
    for n, rank, residue_rank in ((11, 0, 0), (12, 1, 1), (13, 3, 3),
                                  (14, 9, 9), (15, 10, 9)):
        rows = native_returns(n)
        assert rational_rank(rows) == rank
        assert modular_rank(rows, PRIME) == residue_rank
        print(f"Length {n}: ranks over Q and F_p are {rank} and {residue_rank}.")
    basis = []
    for row in rows:
        if modular_rank(basis + [row], PRIME) > len(basis):
            basis.append(row)
        if len(basis) == DEGREE - 1:
            break
    assert len(basis) == DEGREE - 1
    for row in rows:
        determinant = determinant_mod_prime_squared(basis + [row])
        if determinant:
            assert determinant % PRIME == 0
            print(f"A full minor is {determinant // PRIME}p modulo p squared.")
            break
    else:
        raise AssertionError("No full minor with p-adic valuation one")


if __name__ == "__main__":
    main()
