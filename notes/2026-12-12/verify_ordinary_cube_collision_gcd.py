"""Compute and certify the integral polynomial gcd of all binary collisions."""

import argparse
from dataclasses import dataclass
from itertools import product

from sympy import Poly, Symbol, ZZ, isprime

T = Symbol("T")
ZERO = Poly(0, T, domain=ZZ)
UNIT = Poly(1, T, domain=ZZ)
WordPair = tuple[int, int]


def difference(pair: WordPair) -> Poly:
    """Binary words are bit masks, with the low bit at the constant term."""
    left, right = pair
    active = left ^ right
    terms = {}
    while active:
        bit = active & -active
        active -= bit
        terms[(bit.bit_length() - 1,)] = 1 if left & bit else -1
    return Poly.from_dict(terms, (T,), domain=ZZ)


def evaluate(polynomial: Poly, x: int, p: int) -> int:
    value = 0
    for coefficient in polynomial.all_coeffs():
        value = (value * x + int(coefficient)) % p
    return value


@dataclass
class Certificate:
    support_size: int
    merges: int
    gcd: Poly
    witnesses: list[WordPair]
    # Each marked factor of the shortest return has a counterexample or survives.
    marked: dict[Poly, WordPair | None]


def compute(p: int, x: int, width: int) -> Certificate:
    if width < 1 or not isprime(p) or x % p == 0:
        raise ValueError("require a prime p, nonzero x modulo p, and positive width")
    representatives = {0: 0}
    gcd = ZERO
    witnesses = []
    marked = {}
    merges = 0
    power = 1
    for i in range(width):
        following = representatives.copy()
        for value, word in representatives.items():
            target = (value + power) % p
            extended = word | (1 << i)
            if target not in representatives:
                following[target] = extended
                continue
            merges += 1
            if gcd == UNIT and all(pair is not None for pair in marked.values()):
                continue
            pair = (extended, representatives[target])
            row = difference(pair)
            if gcd.is_zero:
                marked = {
                    factor: None
                    for factor, _ in row.factor_list()[1]
                    if evaluate(factor, x, p) == 0
                }
            updated = gcd.gcd(row)
            if updated != gcd:
                witnesses.append(pair)
                gcd = updated
            for factor, counterexample in marked.items():
                if counterexample is None and not row.rem(factor).is_zero:
                    marked[factor] = pair
        representatives = following
        power = (power * x) % p
    return Certificate(len(representatives), merges, gcd, witnesses, marked)


def verify(p: int, x: int, width: int, proof: Certificate) -> None:
    """Bound the gcd in both directions, and check every claimed obstruction."""
    if not __debug__:
        raise RuntimeError("verification requires Python assertions to be enabled")

    def checked_row(pair: WordPair) -> Poly:
        left, right = pair
        assert 0 <= left < 1 << width and 0 <= right < 1 << width and left != right
        row = difference(pair)
        assert evaluate(row, x, p) == 0
        return row

    # Every witness is a genuine collision. Their gcd is the proposed gcd.
    gcd = ZERO
    for pair in proof.witnesses:
        gcd = gcd.gcd(checked_row(pair))
    assert gcd == proof.gcd
    if gcd.is_zero:
        assert proof.support_size == 1 << width and not proof.marked
        endpoints = {0}
        for i in range(width):
            step = pow(x, i, p)
            additions = {(s + step) % p for s in endpoints}
            assert endpoints.isdisjoint(additions)
            endpoints.update(additions)
        assert len(endpoints) == proof.support_size and proof.merges == 0
        return

    # Independently propagate remainders at every prefix. Matching remainders
    # on each merger prove divisibility of every possible collision by gcd.
    endpoints = {0: ZERO}
    variable = Poly(T, T, domain=ZZ)
    residue_power = UNIT.rem(gcd)
    power = 1
    merges = 0
    first_merge_degree = None
    for i in range(width):
        following = endpoints.copy()
        for value, residue in endpoints.items():
            target = (value + power) % p
            candidate = residue + residue_power
            if target in following:
                assert candidate == following[target]
                if first_merge_degree is None:
                    first_merge_degree = i
                merges += 1
            else:
                following[target] = candidate
        endpoints = following
        residue_power = residue_power.mul(variable).rem(gcd)
        power = (power * x) % p
    assert len(endpoints) == proof.support_size and merges == proof.merges

    shortest = checked_row(proof.witnesses[0])
    assert shortest.degree() == first_merge_degree
    expected = {f for f, _ in shortest.factor_list()[1] if evaluate(f, x, p) == 0}
    assert expected == set(proof.marked)
    for factor, pair in proof.marked.items():
        if pair is None:
            assert gcd.rem(factor).is_zero
        else:
            assert not checked_row(pair).rem(factor).is_zero


def exhaustive_gcd(p: int, x: int, width: int) -> Poly:
    powers = [pow(x, i, p) for i in range(width)]
    gcd = ZERO
    for digits in product((-1, 0, 1), repeat=width):
        if any(digits) and sum(a * b for a, b in zip(digits, powers)) % p == 0:
            gcd = gcd.gcd(Poly.from_list(list(reversed(digits)), T, domain=ZZ))
    return gcd


def run(p: int, x: int, width: int, exhaustive: bool) -> Certificate:
    proof = compute(p, x, width)
    verify(p, x, width, proof)
    if exhaustive:
        assert exhaustive_gcd(p, x, width) == proof.gcd
    print(f"p={p} x={x % p} m={width} support={proof.support_size} "
          f"merge_records={proof.merges} gcd={proof.gcd.as_expr()}")
    if proof.gcd.is_zero:
        print("  The binary cube is injective.")
    else:
        print(f"  shortest signed return: {difference(proof.witnesses[0]).as_expr()}")
        for factor, pair in proof.marked.items():
            if pair is None:
                kind = "cyclotomic" if factor.is_cyclotomic else "nontorsion"
                print(f"  native partition at {kind} marked factor {factor.as_expr()}")
            else:
                print(f"  marked factor {factor.as_expr()} excluded by {difference(pair).as_expr()}")
    return proof


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", nargs="?", type=int)
    parser.add_argument("x", nargs="?", type=int)
    parser.add_argument("m", nargs="?", type=int)
    parser.add_argument("--exhaustive", action="store_true",
                        help="also enumerate the full ternary cube")
    args = parser.parse_args()
    if all(value is None for value in (args.p, args.x, args.m)):
        golden = Poly(T**2 - T - 1, T, domain=ZZ)
        for p, x, size, count, expected in ((29, 2, 29, 3, UNIT),
                                            (31, 13, 20, 7, golden),
                                            (31, 19, 20, 7, golden)):
            proof = run(p, x, 5, exhaustive=True)
            assert (proof.support_size, proof.merges, proof.gcd) == (size, count, expected)
    elif any(value is None for value in (args.p, args.x, args.m)):
        parser.error("supply all three positional arguments p, x, m")
    else:
        run(args.p, args.x, args.m, args.exhaustive)


if __name__ == "__main__":
    main()
