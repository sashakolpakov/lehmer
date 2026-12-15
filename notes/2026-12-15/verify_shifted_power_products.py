"""Check the two norm margins and the pairwise Sidon example in F_131."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import prod


def log_bounds(integer):
    # log(x) = 2 sum t^(2k+1)/(2k+1), where t = (x-1)/(x+1).
    t = Fraction(integer - 1, integer + 1)
    terms = 16
    lower = 2 * sum(t ** (2*k+1) / (2*k+1) for k in range(terms))
    tail = 2*t ** (2*terms+1) / ((2*terms+1)*(1-t*t))
    return lower, lower + tail


def check():
    low_two, high_two = log_bounds(2)
    _, high_three = log_bounds(3)
    for h, width, bound in ((4, 5, 975), (6, 2, 938)):
        norm_bound = (high_two + h * high_three) / 12
        norm_bound += Fraction(19*h*width*256, 1000*255) / low_two
        assert norm_bound < Fraction(bound, 1000)
        print(f"{h} factors at width {width}n: norm exponent below {bound}/1000")

    p, x = 131, 49
    n = (p-1).bit_length()
    order = next(k for k in range(1, p) if pow(x, k, p) == 1)
    assert (n, order) == (8, 65)
    powers = [pow(x, i, p) for i in range(1, n+1)]
    pairs = list(combinations_with_replacement(powers, 2))
    assert len({(u+v) % p for u, v in pairs}) == len(pairs) == 36
    assert len({(1-u)*(1-v) % p for u, v in pairs}) == len(pairs)
    for indices in ((1, 4, 7, 8), (2, 6, 6, 6)):
        assert sum(indices) == 20
        readings = tuple(prod(a-powers[i-1] for i in indices) % p for a in (1, 2))
        assert readings == (35, 23)
    sums = {0}
    for i in range(n):
        sums |= {(v+pow(x, i, p)) % p for v in sums}
    assert len(sums) == 123
    print("F_131: both 36-pair tests pass, fourfold readings agree, 123 binary sums")


if __name__ == "__main__":
    check()
