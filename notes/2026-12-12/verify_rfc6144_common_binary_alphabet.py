"""Certify a common alphabet on four disjoint colors at each native Lehmer mark.

Modular root existence at RFC 3526 group 17 is checked in
verify_rfc6144_lehmer_radical.py. This calculation applies to every native
Lehmer root at any prime of the same width.
"""

from flint import arb, ctx, fmpz_poly


def geometric_sum(ratio, length):
    return (ratio**length - 1) / (ratio - 1)


def main():
    ctx.prec = 256
    width = 6143
    colors = 4
    lengths = [(width + colors - 1 - j) // colors for j in range(colors)]
    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    d = lehmer.degree()
    discriminant = (-1)**(d * (d - 1) // 2) * lehmer.resultant(lehmer.derivative())
    assert discriminant == 1332031009
    # The signature and real root bracket are certified by the RFC root proof.
    lower, upper = arb("1.176280818259917"), arb("1.176280818259918")
    assert lehmer(lower) < 0 < lehmer(upper)
    expanding = lower.union(upper)
    assert expanding**colors < 2
    assert arb(width)**d * expanding**(width - 1) < arb(2)**width
    support_product = arb(1)
    difference_product = arb(1)
    log_two = arb(2).log()
    for j, length in enumerate(lengths):
        support_product *= 1 + geometric_sum(expanding**colors, length)
        if j == colors - 1:
            continue
        slope = 2**j
        # The centered fundamental cell of Z[lambda] adds the final term
        # sum_{0<=i<d} s^i to each archimedean diameter.
        def real_width(s):
            left = s**j * geometric_sum(s**colors, length)
            last = s**(colors - 1) * geometric_sum(s**colors, lengths[-1])
            return left + slope * last + geometric_sum(s, d)

        neutral_width = length + slope * lengths[-1] + d
        real_product = real_width(expanding) * real_width(1 / expanding)
        difference_bound = ((arb.pi() / 2)**4 / arb(discriminant).sqrt()
                            * real_product * neutral_width**8)
        print(f"Color {j}, upper bound for log2 of difference support:",
              difference_bound.log() / log_two)
        difference_product *= difference_bound
    common_bits = (support_product / difference_product).log() / log_two
    assert common_bits > arb("1167.94")
    print("Lower bound for log2 of the four-way common alphabet:", common_bits)


if __name__ == "__main__":
    main()
