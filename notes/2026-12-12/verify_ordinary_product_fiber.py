"""Certify a common product of ordinary width-88 endpoints at a marked Salem root."""

from fractions import Fraction
from math import prod


def mask_positions(mask):
    points = [0]
    for i in range(6):
        if mask & (1 << i):
            points += [v + (1 << i) for v in points]
    assert len(set(points)) == len(points)
    return points


def main():
    p = 2**89 - 1
    x = 73305401628558440997814828
    assert (x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1) % p == 0
    width = 88
    shift_total = 56
    factors = [1 + pow(x, 1 << i, p) for i in range(6)]
    target = pow(x, shift_total, p) * prod(factors) % p
    assert target == 130967513335903441455575795
    powers = [pow(x, i, p) for i in range(width)]
    result = {}
    for mask in range(64):
        first = mask_positions(mask)
        second = mask_positions(63-mask)
        for a in range(shift_total+1):
            b = shift_total-a
            if a+max(first) >= width or b+max(second) >= width:
                continue
            u = sum(powers[a+i] for i in first) % p
            v = sum(powers[b+i] for i in second) % p
            assert u and v and u*v % p == target
            if u in result:
                assert result[u] == v
            result[u] = v
    assert len(result) == 2592 and set(result) == set(result.values())
    # The norm bound holds for transfer of pairs at shorter widths at this same mark.
    for n in (8, 10, 12):
        assert (2*n*n)**10 * Fraction(1177, 1000)**(2*(n-1)) < p
    print("Certified 2,592 distinct ordered pairs of width-88 endpoints at one nonzero product.")


if __name__ == "__main__":
    main()
