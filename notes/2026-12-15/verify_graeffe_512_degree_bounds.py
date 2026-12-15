# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Exclude degree and trace-signature pairs at the width-512 Graeffe benchmark."""

from flint import arb

from verify_weighted_graeffe_minima import EXPECTED, LEHMER, score
from verify_mixed_signature_octic_minimum import lower_bound, signature_constants


def check_degree_comparisons():
    for m, (_, p) in EXPECTED.items():
        d = len(p) - 1
        for n, (_, r) in EXPECTED.items():
            if n <= m:
                continue
            q = n // m
            h = len(r) - 1
            assert q * m == n
            p_m, p_n = score(p, m) >> d, score(p, n) >> d
            r_m, r_n = score(r, m) >> h, score(r, n) >> h
            assert p_m**q >= p_n and r_m**q >= r_n
            assert (2**((q-1)*d) * p_m**q * r_n
                    <= 2**((q-1)*h) * r_m**q * p_n)
            assert (q-1)*d < (2*q-1)*h


def main():
    width = 512
    target = score(LEHMER, width)
    assert target == 25153118460299486779910222583251224179712
    assert sum(LEHMER) == -1
    assert target % 2**11 == 2**10
    assert target % 2**56 == 1634822300840960
    signature_constants()
    check_degree_comparisons()

    # A noncyclotomic monic unit polynomial has coefficient one-norm at least 3.
    largest_degree = (target // 3).bit_length() - 1
    assert largest_degree == 132
    # Smyth's nonreciprocal lower bound exceeds 1.3; the degree penalty is
    # unnecessary in this comparison. The census handles winners through 55.
    assert target * 10**width < 13**width

    for d in range(56, largest_degree + 1, 2):
        h = (arb(target) / 2**d).log() / width
        possible = []
        for c in range(d // 4 + 1):
            lower = lower_bound(d, c, h)
            if lower > h:
                continue
            assert lower < h, (d, c, lower, h)
            possible.append(c)

        if d <= 82:
            expected = range(d // 4 + 1)
        elif d == 102:
            expected = range(1, 7)
        elif d < 102:
            last = {84: 19, 86: 18, 88: 17, 90: 16, 92: 15,
                    94: 13, 96: 12, 98: 10, 100: 8}
            expected = range(last[d] + 1)
        else:
            expected = range(0)
        assert possible == list(expected), (d, possible, expected)
        print(f"d={d:3}  signatures remaining: {possible}")


if __name__ == "__main__":
    main()
