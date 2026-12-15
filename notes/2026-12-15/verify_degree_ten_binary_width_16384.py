"""Certify the Gram and volume comparisons at width 16384 with python-flint."""

from math import factorial

from flint import arb, ctx, fmpz, fmpz_mat, fmpz_poly


def power_polynomial():
    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    cubed = [1, -2, 0, 2, -1, -1, -1, 2, 0, -2, 1]
    substituted = [0] * 31
    substituted[::3] = cubed
    assert fmpz_poly(substituted) % lehmer == 0
    return cubed


def determinant_samples(polynomial, lengths):
    degree = len(polynomial) - 1
    ranks = {length - degree for length in lengths}
    starts = list(range(1, 97))
    while starts[-1] < max(ranks):
        last = starts[-1]
        starts.append(min(max(ranks), last + last // 25))
    starts = sorted(set(starts) | ranks)
    sample_indices = set(starts) | {j - 1 for j in starts}
    determinants = {}
    gram = fmpz_mat(degree, degree)
    column = [fmpz(1)] + [fmpz(0)] * (degree - 1)
    for length in range(1, max(lengths) + 1):
        for i in range(degree):
            for j in range(i + 1):
                gram[i, j] += column[i] * column[j]
                gram[j, i] = gram[i, j]
        if length - degree in sample_indices:
            determinants[length - degree] = gram.det()
        overflow = column[-1]
        shifted = [0] + column[:-1]
        column = [a - overflow * b for a, b in zip(shifted, polynomial[:-1])]
    return starts, determinants


def collision_exponent(length, degree, starts, determinants, variance):
    rank = length - degree
    local_starts = [j for j in starts if j <= rank]
    correction = arb(0)
    for j, end in zip(local_starts, local_starts[1:] + [rank + 1]):
        ratio = arb(determinants[j]) / determinants[j - 1]
        q = (-2 * arb.pi()**2 * variance / ratio).exp()
        series = 1 + 2 * (q + q**4 + q**9 / (1 - q**7))
        correction += (end - j) * series.log()
    return (arb(degree) / 2 * (2 * arb.pi() * variance).log()
            + arb(determinants[rank]).log() / 2 - correction)


def main():
    ctx.prec = 128
    width = 16384
    bias = arb(99) / 500
    variance = arb(158) / 125
    lengths = [len(range(j, width, 3)) for j in range(3)]
    polynomial = power_polynomial()
    degree = len(polynomial) - 1
    starts, determinants = determinant_samples(polynomial, lengths)
    exponent = sum(collision_exponent(length, degree, starts, determinants, variance)
                   for length in lengths) / 3
    deficit = exponent - width * (arb(59) / 50).log()

    # The neutral-volume verifier gives E|det| > 4.33; 4.30 suffices here.
    volume = (2 * bias * width)**8 * (arb(43) / 10) / factorial(8)
    trace = width * (1 - 4 * bias**2) + 32 * bias**2
    gain = volume.log() - 4 * (arb.pi() * arb(1).exp() * trace / 4).log()
    assert deficit > -arb(19875) / 1000
    assert gain > arb(19907) / 1000
    assert deficit + gain > arb(33) / 1000
    largest_base = arb(590001) / 500000
    assert exponent + gain > width * largest_base.log()
    # Upper embedding-box estimate in the neutral-volume crossover note.
    next_width = 2 * width
    lower_root = arb(117628) / 100000
    upper_root = arb(117629) / 100000
    volume_constant = (arb(16) / 36497 * (arb(1001) / 1000)**2
                       * lower_root / (lower_root - 1)**2
                       * (arb(32) / 35)**8 / (24 * (arb(314) / 100)**4))
    upper_log = (volume_constant.log() + 8 * (next_width + arb(7) / 10).log()
                 + next_width * upper_root.log())
    assert upper_log < next_width * (arb(1179) / 1000).log()
    print("Log collision bound minus n log(59/50):", deficit)
    print("Lower bound for the gain from the neutral coordinates:", gain)
    print("Certified log surplus:", deficit + gain)
    print("First dyadic crossing is 32768 throughout [1179/1000, 590001/500000]")


if __name__ == "__main__":
    main()
