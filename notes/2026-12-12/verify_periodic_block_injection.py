"""Exact finite checks of the periodic quotient bound at the golden ratio."""

from fractions import Fraction
from itertools import product


def powers(length):
    a, b = 1, 0
    columns = []
    for _ in range(length):
        columns.append((a, b))
        a, b = b, a + b
    return columns


def support(columns, cap):
    values = {(0, 0)}
    for a, b in columns:
        values = {(v + j * a, w + j * b)
                  for v, w in values for j in range(cap + 1)}
    return values


def residue_map(n):
    # Multiplication by 1+beta^n in the basis 1,beta, with beta²=beta+1.
    a, b = powers(n + 1)[-1]
    a += 1
    det = abs(a * (a + b) - b * b)

    def residue(v, w):
        return (((a + b) * v - b * w) % det, (-b * v + a * w) % det)

    return residue


def check(m, k):
    cols = powers(max(m * k, 2 * m))
    reduce = residue_map(m * k)
    for cap in range(2, 5):
        target_size = len(support(cols[:2 * m], cap))
        for correction_cap in range(1, cap):
            base_size = len(support(cols[:m], cap - correction_cap))
            corrections = support(cols[:m * k], correction_cap)
            classes = {reduce(*z) for z in corrections}
            assert target_size ** k >= len(classes) * base_size ** k

    # Every second power is dissociated since beta² > 2.
    sites = cols[:m * k:2]
    best_weight = {}
    for bits in product((0, 1), repeat=len(sites)):
        v = sum(e * a for e, (a, b) in zip(bits, sites))
        w = sum(e * b for e, (a, b) in zip(bits, sites))
        key = reduce(v, w)
        weight = Fraction(1, 2 ** sum(bits))
        best_weight[key] = max(best_weight.get(key, 0), weight)
    base = len(support(cols[:m], 1))
    target = len(support(cols[:2 * m], 1))
    assert Fraction(target, base) ** k >= sum(best_weight.values())


if __name__ == "__main__":
    for m in range(1, 5):
        for k in range(1, 5):
            check(m, k)
    print("Verified 96 digit-cap inequalities and 16 weighted binary inequalities.")
