"""Log-harmonic covariances, exact truncated Fourier congruences, and local rational rays."""

from collections import Counter
from fractions import Fraction
from math import cos, exp, fsum, gcd, isqrt, log, pi, prod, sin, sqrt


def short_ratio(p, r, cutoff):
    """Recover the unique ±u/v by convergents; both u and v must be at most cutoff."""
    assert 2 * cutoff**2 < p and 0 < r < p
    a, b = r, p
    previous, current = 1, 0
    while b:
        quotient, remainder = divmod(a, b)
        previous, current = current, quotient * current + previous
        if current > cutoff:
            break
        u = r * current % p
        if 2 * u > p:
            u -= p
        if 0 < abs(u) <= cutoff and gcd(u, current) == 1:
            return Fraction(u, current)
        a, b = b, remainder
    return None


def coefficient(k):
    return Fraction(1 if abs(k) % 2 else -1, 2 * abs(k))


def exact_truncation(p, r, cutoff):
    coefficients = {k % p: coefficient(k) for k in range(-cutoff, cutoff + 1) if k}
    return sum((value * coefficients.get(-r * k % p, 0) for k, value in coefficients.items()), Fraction())


def ray_truncation(ratio, cutoff):
    if ratio is None:
        return Fraction()
    u, v = abs(ratio.numerator), ratio.denominator
    return sum(
        (Fraction((-1) ** ((u + v) * m), 2 * u * v * m**2)
         for m in range(1, 1 + cutoff // max(u, v))),
        Fraction(),
    )


def kernel(ratio):
    if ratio is None:
        return 0.0
    u, v = abs(ratio.numerator), ratio.denominator
    return pi**2 / (12 * u * v) * (1 if (u + v) % 2 == 0 else -0.5)


def direct_case(p, x, cutoff, label, remote=None):
    n = p.bit_length()
    logf = [log(2 * sin(pi * abs(p - 2 * h) / (2 * p))) for h in range(p)]
    assert abs(fsum(logf[1:]) / (p - 1)) < 1e-12
    # For comparison with the truncated Fourier series, bound both L2 norms
    # using the alternating tails in the frequency aliases at ±k mod p.
    alias_l2 = 2 / sqrt(p)
    full_l2 = pi / sqrt(12) + alias_l2
    l2_error = alias_l2 + 1 / sqrt(2 * cutoff)
    covariance_error = (full_l2 + pi / sqrt(12)) * l2_error
    nonzero_correction = (full_l2**2 + log(2)**2) / (p - 1)
    covariance_error += nonzero_correction

    # Multiplication by r permutes the positive cosine frequencies modulo signs.
    # Bound mixed-frequency terms by H_cutoff/cutoff and high-high terms by
    # the sum of their squares. This also verifies the stronger logarithmic tail.
    count = (p - 1) // 2
    alias_maximum = 8 / (3 * p)
    alias_error = alias_maximum * (1 + log(count)) + count * alias_maximum**2 / 2
    mixed_and_high = (1 + log(cutoff) + 0.5) / cutoff
    permutation_error = alias_error + (log(2) / p)**2 + mixed_and_high + nonzero_correction

    for k in (1, 2, 7, cutoff, p // 3):
        discrete = fsum(v * cos(2 * pi * ((k * h) % p) / p) for h, v in enumerate(logf)) / p
        assert abs(discrete - float(coefficient(k))) <= p / (p**2 - k**2) + 1e-13

    covariances = []
    hits = []
    for s in range(n):
        r = pow(x, s, p)
        covariance = fsum(logf[h] * logf[h * r % p] for h in range(1, p)) / (p - 1)
        ratio = short_ratio(p, r, cutoff)
        truncated = exact_truncation(p, r, cutoff)
        assert truncated == ray_truncation(ratio, cutoff)
        assert abs(covariance - float(truncated)) < min(covariance_error, permutation_error)
        assert abs(float(truncated) - kernel(ratio)) <= 1 / cutoff + 1e-13
        covariances.append(covariance)
        hits.append(ratio)
    if remote:
        stride, target = remote
        assert abs(hits[stride]) == target
        assert (covariances[stride] > 0) == (kernel(target) > 0)
    else:
        stride = 1
    max_error = max(abs(v - kernel(q)) for v, q in zip(covariances, hits))
    print(f"{label}: p={p}, x={x}, lag={stride}, cov={covariances[stride]:.7f}, "
          f"prediction={kernel(hits[stride]):.7f}, maximum entry error={max_error:.5f}")
    return covariances


def check_reconstruction():
    for p in (101, 503, 1009):
        cutoff = isqrt((p - 1) // 2)
        table = {}
        for v in range(1, cutoff + 1):
            for u in range(1, cutoff + 1):
                if gcd(u, v) == 1:
                    for signed in (u, -u):
                        key = signed * pow(v, -1, p) % p
                        assert key not in table
                        table[key] = Fraction(signed, v)
        assert all(short_ratio(p, r, cutoff) == table.get(r) for r in range(1, p))


def check_local_ray(p, x, n, hits, z):
    # 2*z^(4*length) < p permits comparison of all pairs of relative hits.
    length, product_bound = 0, 2
    while product_bound * z**4 < p:
        product_bound *= z**4
        length += 1
    length = max(1, length)
    chosen = [
        (s, abs(q)) for s, q in enumerate(hits)
        if s and q is not None and abs(q.numerator) * q.denominator <= z
    ]
    comparisons = 0
    for first in range(1, n, length):
        cell = [(s, q) for s, q in chosen if first <= s < first + length]
        if not cell:
            continue
        start, root = cell[0]
        differences = [(s - start, q / root) for s, q in cell[1:]]
        assert len(cell) <= (z**2).bit_length()
        for i, (delta, q) in enumerate(differences):
            residue = q.numerator * pow(q.denominator, -1, p) % p
            assert pow(x, delta, p) in (residue, -residue % p)
            assert q != 1
            for epsilon, other in differences[:i]:
                assert q**epsilon == other**delta
                comparisons += 1
    assert len(chosen) <= ((n - 2) // length + 1) * (z**2).bit_length()
    return comparisons


def check_natural_width():
    # The Mersenne prime permits the actual cutoff n^4 with 2n^8<p.
    # These are exact modular and truncated-kernel tests; the full p-point
    # covariance is evaluated only in the smaller-prime cases.
    p = 2**61 - 1
    n = p.bit_length()
    cutoff = n**4
    assert 2 * cutoff**2 < p
    comparisons = 0
    for u, v, stride in ((2, 1, 1), (3, 5, 1), (2, 3, 23), (5, 7, 37)):
        assert gcd(stride, p - 1) == 1
        x = pow(u * pow(v, -1, p) % p, pow(stride, -1, p - 1), p)
        hits = [short_ratio(p, pow(x, s, p), cutoff) for s in range(n)]
        assert abs(hits[stride]) == Fraction(u, v)
        assert all(pow(x, s, p) not in (1, p - 1) for s in range(1, n))
        for z in (2, 4, 8, 16, 32, 64, 128, 256, cutoff):
            comparisons += check_local_ray(p, x, n, hits, z)
        if stride > 1:
            target = u * v
            first = next(s for s in range(1, n) if hits[s] is not None
                         and abs(hits[s].numerator) * hits[s].denominator <= target)
            assert first == stride
            print(f"Natural cutoff n={n}, Y={cutoff}: first return of product-height ≤{target} "
                  f"is at lag {first}, yielding {hits[first]}")
    assert comparisons
    print(f"All-prime local interval test: {comparisons} exact rational power identities")


def multiply_plastic(z):
    a, b, c = z
    return c, a + c, b


def multiply_salem(z):
    a, b, c, d, e, f = z
    return -f, a, b + f, c + f, d + f, e


def gram_determinant(matrix):
    """Fraction-free elimination; all leading principal minors are positive."""
    a = [row[:] for row in matrix]
    previous, d = 1, len(a)
    for k in range(d - 1):
        pivot = a[k][k]
        assert pivot > 0
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                numerator = a[i][j] * pivot - a[i][k] * a[k][j]
                a[i][j], remainder = divmod(numerator, previous)
                assert not remainder
        previous = pivot
    return a[-1][-1]


def square_matrix_product(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, column)) for column in columns] for row in a]


def integral_gram_determinants(polynomial, widths):
    # Column j of M represents b^(j+1) in b's own power basis. Double the
    # width using G_{2n} = G_n + M^n G_n (M^n)^T with integer arithmetic.
    d = len(polynomial) - 1
    matrix = [[int(i == j + 1) if j < d - 1 else -polynomial[i] for j in range(d)] for i in range(d)]
    gram = [[int(i == j == 0) for j in range(d)] for i in range(d)]
    determinants = {}
    n = 1
    while n < max(widths):
        shifted = square_matrix_product(square_matrix_product(matrix, gram), list(zip(*matrix)))
        gram = [[a + b for a, b in zip(row, delta)] for row, delta in zip(gram, shifted)]
        matrix = square_matrix_product(matrix, matrix)
        n *= 2
        if n in widths:
            determinants[n] = gram_determinant(gram)
    return determinants


def check_salem_gram():
    # In both integral power bases sqrt(det G_n) ~ λ^(n−1)n² / (229(1−λ^−2)).
    polynomial = (1, 0, -1, -1, -1, 0, 1)
    # Writing w=λ², the original equation gives w³−w²−w+1=λ³.
    half = (1, -1, -1, 1)
    squared = [sum(a*b for i, a in enumerate(half) for j, b in enumerate(half) if i+j == k) for k in range(7)]
    squared[3] -= 1
    assert squared == [1, -2, -1, 3, -1, -2, 1]
    # The reciprocal lift of g=z³−4z−1 has discriminant disc(g)²g(2)g(−2).
    # τ=τ⁴−τ²−1+τ⁻² and τ² is a unit, so both power bases give the same order.
    def trace_polynomial(z):
        return z**3 - 4*z - 1

    assert (-4*(-4)**3 - 27)**2 * trace_polynomial(2) * trace_polynomial(-2) == 229**2
    low, high = 1.0, 2.0
    for _ in range(60):
        mid = (low + high) / 2
        if mid**6 - mid**4 - mid**3 - mid**2 + 1 < 0:
            low = mid
        else:
            high = mid
    widths = (128, 1024, 8192)
    gram_values = []
    for power, coefficients in enumerate((polynomial, squared), 1):
        base = low**power
        determinants = integral_gram_determinants(coefficients, widths)
        gram_values.append(determinants)
        for width in widths:
            log_prediction = (width - 1) * log(base) + 2 * log(width) - log(229 * (1 - base**-2))
            ratio = exp(0.5 * log(determinants[width]) - log_prediction)
            assert abs(ratio - 1) < 5 / width
    limit = 1 / (1 + low**-2)
    for width in widths:
        paired = exp((log(gram_values[1][width]) - log(gram_values[0][width])) / 2 - (width - 1) * log(low))
        assert abs(paired / limit - 1) < 5 / width
        print(f"n={width}: paired exact Gram ratio / τ^(n−1)={paired:.8f}, limiting value={limit:.8f}")


def paired_transforms(p, roots, x, multiply, expected):
    """Compare direct modular dynamic programming, the native quotient and all frequencies."""
    assert all(p % d for d in range(2, isqrt(p) + 1))
    degree, n = len(roots), p.bit_length()
    unit = (1,) + (0,) * (degree - 1)
    leading = unit
    for _ in range(degree):
        leading = multiply(leading)
    assert len(set(roots)) == degree and x in roots
    for root in roots:
        assert (root**degree - sum(c * root**i for i, c in enumerate(leading))) % p == 0

    magnitudes = [abs(cos(pi * h / p)) for h in range(p)]
    for power, (native_count, modular_stats, tails) in enumerate(expected, 1):
        native = Counter({(0,) * degree: 1})
        modular = Counter({0: 1})
        mark = pow(x, power, p)
        for width in range(1, n + 1):
            next_native = Counter()
            for z, frequency in native.items():
                for _ in range(power):
                    z = multiply(z)
                next_native[z] += frequency
                next_native[(z[0] + 1, *z[1:])] += frequency
            native = next_native
            weight = pow(mark, width - 1, p)
            translated = {(a + weight) % p: m for a, m in modular.items()}
            modular.update(translated)
            if degree == 6 and width == 12:
                assert len(modular) == len(native) == (2762, 4088)[power - 1]

        reduced = Counter()
        basis = [pow(x, i, p) for i in range(degree)]
        for z, frequency in native.items():
            residue = sum(c * weight for c, weight in zip(z, basis)) % p
            reduced[residue] += frequency
        assert reduced == modular
        pairs = sum(m * m for m in modular.values())
        assert (len(modular), pairs, max(modular.values())) == modular_stats
        assert len(native) == native_count

        powers = [pow(mark, i, p) for i in range(n)]
        spectrum = [prod(magnitudes[h * y % p] for y in powers) for h in range(1, p)]
        assert abs((1 + fsum(v * v for v in spectrum)) / p - pairs / 4**n) < 1e-12
        levels = (0.1, 0.25, 0.5)
        assert all(abs(v - level) > 1e-12 for v in spectrum for level in levels)
        assert tuple(sum(v >= level for v in spectrum) for level in levels) == tails
        print(f"p={p}, n={n}, mark={mark}: support={len(modular)} (native={len(native)}), "
              f"pairs={pairs}, max fiber={max(modular.values())}, counts at {levels}={tails}")


def main():
    check_reconstruction()
    p = 100_003
    cutoff = 137
    for u, v in ((2, 1), (3, 1), (3, 5), (-2, 3), (5, 7)):
        direct_case(p, u * pow(v, -1, p) % p, cutoff, f"rational {u}/{v}", (1, Fraction(abs(u), v)))
    for stride, u, v in ((11, 2, 1), (13, 3, 5)):
        assert gcd(stride, p - 1) == 1
        x = pow(u * pow(v, -1, p) % p, pow(stride, -1, p - 1), p)
        direct_case(p, x, cutoff, f"remote power {u}/{v}", (stride, Fraction(u, v)))
    torsion = direct_case(1009, 1, 20, "torsion obstruction")
    assert max(torsion) == min(torsion) and len(torsion) * torsion[0] > 7
    check_natural_width()
    paired_transforms(131011, (283, 12745, 117983), 12745, multiply_plastic, (
        (2094, (2094, 24514208, 454), (1254, 648, 244)),
        (33360, (33360, 679280, 17), (36, 16, 4)),
    ))
    paired_transforms(130147, (11976, 34482, 35864, 49614, 57823, 70535), 11976, multiply_salem, (
        (46700, (45308, 811464, 31), (86, 18, 0)),
        (130120, (85075, 249904, 6), (6, 0, 0)),
    ))
    check_salem_gram()


if __name__ == "__main__":
    main()
