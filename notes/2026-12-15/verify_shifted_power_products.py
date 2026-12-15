"""Check both norm margins, the small example, and all cost-four signs through 32n."""

from fractions import Fraction
from itertools import combinations_with_replacement
from math import isqrt, prod


def log_bounds(integer):
    # log(x) = 2 sum t^(2k+1)/(2k+1), where t = (x-1)/(x+1).
    t = Fraction(integer - 1, integer + 1)
    terms = 16
    lower = 2 * sum(t ** (2*k+1) / (2*k+1) for k in range(terms))
    tail = 2*t ** (2*terms+1) / ((2*terms+1)*(1-t*t))
    return lower, lower + tail


def prime_by_trial_division(integer):
    return integer > 2 and integer % 2 and all(integer % d for d in range(3, isqrt(integer)+1, 2))


def full_span_example():
    p, x = 2_102_494_499_747, 687_388_747_788
    factors = (191, 593, 2447, 3793)
    assert prime_by_trial_division(p) and all(prime_by_trial_division(q) for q in factors)
    order = prod(factors)
    assert 2*order == p-1 and pow(x, order, p) == 1
    assert all(pow(x, order//q, p) != 1 for q in factors)
    n = (p-1).bit_length()
    assert n == 41
    powers = [pow(x, i, p) for i in range(32*n+1)]
    for indices in ((1, 7, 10, 14), (3, 6, 11, 12)):
        assert sum(indices) == 32
        readings = tuple(prod(a-powers[i] for i in indices) % p for a in (1, 2))
        assert readings == (606_927_920_457, 948_436_902_813)

    def up_to_sign(value):
        value %= p
        return min(value, p-value)

    # All formal vectors of cost <=2, up to global sign, that contain the
    # constant monomial, together with zero. A collision of cost <=4 can
    # always be shifted so that at least one of its two vectors is here.
    anchors = {0, 1, 2}
    for v in powers[1:]:
        anchors.update((up_to_sign(1+v), up_to_sign(1-v)))
    assert len(anchors) == 2*len(powers)+1 == 2627

    # Count the preimages of this small set among all formal vectors.
    hits = 1  # the zero vector
    for i, v in enumerate(powers):
        hits += up_to_sign(v) in anchors
        hits += up_to_sign(2*v) in anchors
        for j in range(i):
            w = powers[j]
            hits += up_to_sign(v+w) in anchors
            hits += up_to_sign(v-w) in anchors
    assert hits == len(anchors)
    print("Inclusive span 1312: all 1,725,283 signed vectors through cost two "
          "are distinct modulo sign; balanced fourfold readings agree")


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
    full_span_example()
