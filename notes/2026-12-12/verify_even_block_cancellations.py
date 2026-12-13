"""Exact checks for full-word collisions and a prescribed number of active blocks."""

from fractions import Fraction
from itertools import product
from math import ceil, comb, factorial


def binary_counts(p, x, width):
    """Endpoint multiplicities from successive additions of one fair bit."""
    counts = [1] + [0] * (p - 1)
    power = 1
    for _ in range(width):
        counts = [value + counts[(index - power) % p] for index, value in enumerate(counts)]
        power = power * x % p
    return counts


def block_returns(p, x, width, blocks, max_active):
    full = binary_counts(p, x, width * blocks)
    rho = Fraction(sum(n * n for n in full), 4 ** (width * blocks))

    block = binary_counts(p, x, width)
    differences = [sum(n * block[(i - z) % p] for i, n in enumerate(block)) for z in range(p)]
    nonzero = [(z, n) for z, n in enumerate(differences) if z and n]
    nonzero_count = sum(n for _, n in nonzero)
    pi = Fraction(differences[0], 4**width)
    assert 0 < pi <= Fraction(1, 2) and sum(differences) == 4**width

    # The coefficient of degree j counts choices of j positions and their word pairs.
    layers = [[0] * p for _ in range(max_active + 1)]
    layers[0][0] = 1
    dilation = 1
    step = pow(x, width, p)
    for i in range(blocks):
        shifts = [(z * dilation % p, n) for z, n in nonzero]
        for j in range(min(i + 1, max_active), 0, -1):
            source = layers[j - 1]
            target = layers[j]
            for z, n in shifts:
                for h, value in enumerate(source):
                    target[(h + z) % p] += n * value
        dilation = dilation * step % p

    beta = []
    for j, row in enumerate(layers):
        total = comb(blocks, j) * nonzero_count**j
        assert sum(row) == total
        beta.append(Fraction(row[0], total))
    if max_active == blocks:
        # Reinsert the zero differences; this must recover the independent full-word count.
        mixture = sum(
            comb(blocks, j) * pi ** (blocks - j) * (1 - pi) ** j * value
            for j, value in enumerate(beta)
        )
        assert mixture == rho
    return rho, beta, pi


def krawtchouk_spectrum(blocks, j):
    """Integer eigenvalue numerators indexed by the number of minus signs."""
    previous = 0
    current = comb(blocks, j)
    result = [current]
    for level in range(blocks):
        # Count neighboring sign vectors by changing a single coordinate.
        numerator = (blocks - 2 * j) * current - level * previous
        following, remainder = divmod(numerator, blocks - level)
        assert remainder == 0
        result.append(following)
        previous, current = current, following
    return result


def check_small_spectra():
    for blocks in range(2, 14):
        for j in range(1, blocks + 1):
            spectrum = krawtchouk_spectrum(blocks, j)
            for level, value in enumerate(spectrum):
                overlap_min = max(0, j - blocks + level)
                overlap_max = min(j, level)
                expected = sum(
                    (-1) ** h * comb(level, h) * comb(blocks - level, j - h)
                    for h in range(overlap_min, overlap_max + 1)
                )
                assert value == expected


def check_modular(p, x, width, blocks, max_active):
    rho, beta, _ = block_returns(p, x, width, blocks, max_active)
    records = []
    for j in range(2, max_active + 1, 2):
        worst = Fraction(min(krawtchouk_spectrum(blocks, j)), comb(blocks, j))
        assert rho <= beta[j] - min(0, worst), (p, x, width, blocks, j)
        assert (1 - worst) * rho + worst <= beta[j]
        records.append((j, beta[j], rho, worst))
    return records


def check_cauchy(j, s):
    """At K=j*s^2 the circle radius 1/s makes the coefficient estimate rational."""
    blocks = j * s**2
    total = comb(blocks, j)
    spectrum = krawtchouk_spectrum(blocks, j)
    # At a negative eigenvalue, |t| <= 2 sqrt(jK) = 2js.
    negative = [(level, value) for level, value in enumerate(spectrum) if value < 0]
    assert negative and all(abs(blocks - 2 * level) <= 2 * j * s for level, _ in negative)
    worst = -Fraction(min(value for _, value in negative), total)
    t_bound = 2 * j * s
    # The paired-factor bound increases in |t| because (1+q)^2 >= 1+q^2.
    numerator = (s * s + 1) ** ((blocks - t_bound) // 2) * (s + 1) ** t_bound
    denominator = s ** (blocks - j) * total
    cauchy = Fraction(numerator, denominator)
    assert worst <= cauchy

    # The Taylor partial sum is an exact rational lower bound on e^5.
    # Bounding the actual circle majorant below this stricter cutoff proves
    # the note's claimed bound for these test parameters with no float comparison.
    lower_exp5 = sum(Fraction(5**h, factorial(h)) for h in range(18))
    claimed = (lower_exp5 * j / blocks) ** (j // 2)
    assert cauchy <= claimed < 1
    return blocks, j, worst, cauchy, claimed


def check_bulk_spectrum(blocks, j):
    """Check the root band and the orthogonality bound at a fixed positive density."""
    total = comb(blocks, j)
    numerators = krawtchouk_spectrum(blocks, j)
    band = 4 * j * (blocks - j + 1)
    multiplicity = 1
    square_sum = 0
    smallest_band_weight = None
    for level, value in enumerate(numerators):
        inside = (blocks - 2 * level) ** 2 <= band
        assert inside or value >= 0
        if inside:
            if smallest_band_weight is None or multiplicity < smallest_band_weight:
                smallest_band_weight = multiplicity
        square_sum += multiplicity * value**2
        multiplicity = multiplicity * (blocks - level) // (level + 1)
    assert square_sum == 2**blocks * total and smallest_band_weight is not None
    bound_squared = Fraction(2**blocks, smallest_band_weight * total)
    assert Fraction(min(numerators), total) ** 2 <= bound_squared < 1


def check_biased_spectrum(blocks, j, u, direct=False):
    density = Fraction(j, blocks)
    mean = 1 - (1 + u) * density
    cutoff = blocks * mean**2 / 6
    base = 1 - (1 - u) * density
    envelope = Fraction(1)
    previous, value = Fraction(0), Fraction(1)
    worst = value
    for level in range(blocks + 1):
        if direct:
            coefficients = (
                comb(j, h) * comb(blocks - j, level - h) * (-u) ** h
                for h in range(max(0, level - blocks + j), min(level, j) + 1)
            )
            assert value == sum(coefficients) / comb(blocks, level)
        assert abs(value) <= envelope
        if mean > 0 and level <= cutoff:
            assert value > 0
        if mean == 0 and level == 2:
            assert value == -u / (blocks - 1)
        if level == 1:
            assert value == mean
        worst = min(worst, value)
        if level < blocks:
            coefficient = blocks * mean - (1 - u) * level
            following = (coefficient * value - u * level * previous) / (blocks - level)
            if mean > 0 and level <= cutoff:
                assert following >= mean * value / 2
            previous, value = value, following
            envelope *= base

    if mean > 0:
        # Every negative mode has integer level at least ceil(cutoff).
        assert -worst <= base ** ceil(cutoff)
    return worst


def check_biased_returns():
    count = odd_above_half = 0
    for p, x, width in ((3, 1, 2), (5, 2, 2), (7, 3, 3), (11, 2, 4)):
        for blocks in range(2, 13):
            rho, beta, pi = block_returns(p, x, width, blocks, blocks)
            u = pi / (1 - pi)
            assert 0 < u <= Fraction(3, 5)
            for j in range(1, blocks + 1):
                worst = check_biased_spectrum(blocks, j, u, direct=True)
                assert beta[j] >= rho + (1 - rho) * worst
                count += 1
                odd_above_half += j % 2 == 1 and Fraction(1, 2) < Fraction(j, blocks) < 1 - pi
    assert odd_above_half
    print(f"Biased modular bounds: {count}, including {odd_above_half} odd sizes strictly between half and activation")

    for p, x, width, blocks, j in ((3, 1, 2, 960, 481), (5, 2, 2, 384, 211)):
        rho, beta, pi = block_returns(p, x, width, blocks, j)
        u = pi / (1 - pi)
        density = Fraction(j, blocks)
        assert j % 2 and Fraction(1, 2) < density < 1 - pi
        mean = 1 - (1 + u) * density
        cutoff = blocks * mean**2 / 6
        base = 1 - (1 - u) * density
        worst = check_biased_spectrum(blocks, j, u)
        assert beta[j] >= rho + (1 - rho) * worst
        # The floor yields a rational upper bound for the stated fractional-power error.
        error = base ** int(cutoff)
        assert -worst <= error < rho
        print(
            f"Biased K={blocks} j={j} pi={pi}: rho={float(rho):.6g} beta={float(beta[j]):.6g}, "
            f"negative magnitude={-float(worst):.3g}, rounded error={float(error):.3g}"
        )

    for blocks, threshold, u in ((640, 400, Fraction(3, 5)), (512, 384, Fraction(1, 3))):
        at = check_biased_spectrum(blocks, threshold, u)
        above = check_biased_spectrum(blocks, threshold + 1, u)
        assert at <= -u / (blocks - 1) and above <= -(1 + u) / blocks
    print("Biased obstructions at and one site above both natural activation thresholds passed")


def main():
    check_small_spectra()
    checks = forced = needs_error = 0
    for p in (3, 5, 7, 11):
        for x, width, blocks in product(range(1, p), (1, 2, 3), (2, 5, 8)):
            for _, beta, rho, worst in check_modular(p, x, width, blocks, blocks):
                checks += 1
                forced += rho + worst > 0
                needs_error += beta < rho
    assert forced and needs_error
    print(f"Small-prime exact bounds: {checks}; positive lower bounds: {forced}; beta < rho: {needs_error}")

    for p, x, width, blocks, j in (
        (257, 2, 1, 8, 4),
        (127, 1, 3, 32, 6),
        (101, 2, 2, 80, 4),
        (3, 2, 2, 2048, 8),
        (7, 3, 3, 2304, 4),
    ):
        _, beta, rho, worst = check_modular(p, x, width, blocks, j)[-1]
        if p == 257:
            assert beta == 0 < rho
        else:
            assert rho + worst > 0
        print(
            f"p={p} x={x} b={width} K={blocks} j={j}: "
            f"rho={float(rho):.8g} beta={float(beta):.8g} min_k={float(worst):.8g}"
        )

    for j, s in ((2, 16), (4, 24), (8, 16), (12, 24), (20, 32), (40, 16)):
        blocks, j, worst, cauchy, claimed = check_cauchy(j, s)
        print(
            f"Cauchy K={blocks} j={j}: negative magnitude={float(worst):.3g}, "
            f"circle bound={float(cauchy):.3g}, theorem bound~{float(claimed):.3g}"
        )

    for blocks, j in ((1024, 64), (1024, 196), (1024, 320), (1024, 448), (4096, 1920)):
        check_bulk_spectrum(blocks, j)
    for blocks in (64, 256, 1024):
        j = blocks // 2
        assert Fraction(krawtchouk_spectrum(blocks, j)[2], comb(blocks, j)) == Fraction(-1, blocks - 1)
    print("Five bulk orthogonality bounds below 1 and three half-density obstructions passed")
    check_biased_returns()


if __name__ == "__main__":
    main()
