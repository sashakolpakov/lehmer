"""Count the negative eigenvalues in dyadic bands for the 520-site prime example."""

from flint import arb, ctx, fmpz_mat, fmpz_poly

from verify_lehmer_radical_annulus import power_and_gram


def sign_variations(coefficients):
    signs = [1 if c > 0 else -1 for c in coefficients if c != 0]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def main():
    ctx.prec = 192
    width = 520
    variable = fmpz_poly([0, 1])
    poly = variable**30 - variable**16 - variable**15 - variable**14 + 1
    degree = poly.degree()
    shift = fmpz_mat(degree, degree)
    for i in range(degree - 1):
        shift[i, i + 1] = 1
    for i in range(degree):
        shift[degree - 1, i] = -poly[i]
    first = fmpz_mat(degree, degree)
    first[0, 0] = 1
    _, gram = power_and_gram(shift, first, width)
    power = shift**0
    traces = []
    for _ in range(degree):
        traces.append(sum(power[i, i] for i in range(degree)))
        power = power * shift
    form = fmpz_mat([[traces[abs(i-j)] for j in range(degree)] for i in range(degree)])
    # Nonzero eigenvalues of -T are the eigenvalues of -G*form.
    characteristic = (-gram * form).charpoly()
    negative_count = sign_variations(characteristic.coeffs())
    assert negative_count == 5
    largest_thresholds = [None] * negative_count
    for exponent in range(100):
        count = sign_variations(characteristic(variable + (1 << exponent)).coeffs())
        if count == 0:
            break
        for i in range(count):
            largest_thresholds[i] = exponent
    assert count == 0 and largest_thresholds == [51, 47, 46, 32, 32]
    print("Dyadic exponents of negative eigenvalue magnitudes:", largest_thresholds)

    lower_moduli = []
    for i, exponent in enumerate(largest_thresholds):
        lo, hi = 0, 10000
        while hi - lo > 1:
            mid = (lo + hi) // 2
            radius = 1 + arb(mid) / 10000
            cost = (radius**width - radius**(-width)) / (radius - 1 / radius) - width
            if (negative_count - i) * cost < (1 << exponent):
                lo = mid
            else:
                hi = mid
        assert lo > 0
        lower_moduli.append(lo)
    log_mass = sum((1 + arb(t) / 10000).log() for t in lower_moduli)
    print("Lower expanding moduli = 1 + t / 10000, with t =", lower_moduli)
    print("Lower bound on log Mahler measure from these bands:", log_mass)
    assert lower_moduli == [627, 573, 564, 369, 384]
    assert log_mass > arb("0.24531")


if __name__ == "__main__":
    main()
