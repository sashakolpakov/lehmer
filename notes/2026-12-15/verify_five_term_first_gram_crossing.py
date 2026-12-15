"""Certify the first Gram ratio at most two for the five-term prime family.

Floats propose a short dyadic polynomial. All acceptance tests use exact integers.
"""

from collections import defaultdict
from math import isqrt, sqrt


SCALE = 1 << 48
STRIP_RADIUS = 128
STRIP_SYMBOL = {(0, 0): 1, (1, -1): -1, (1, 0): -1, (1, 1): -1, (2, 0): 1}


def lower_certificate(energy, central, residual_squared, norm_bound):
    """Exclude every competitor of energy at most two and norm at most norm_bound."""
    residual_ceiling = isqrt(residual_squared) + 1
    return central - norm_bound * residual_ceiling > isqrt(2 * energy) + 1


def allowed(lane, offset, edge):
    return (
        (lane == 0 and offset >= 0)
        or 0 < lane < 6
        or (lane == 6 and offset < edge)
    )


def strip_candidate(edge):
    """Propose a dyadic predictor by solving the narrow positive definite system."""
    sites = [
        (lane, offset)
        for offset in range(-STRIP_RADIUS, STRIP_RADIUS + 1)
        for lane in range(7)
        if allowed(lane, offset, edge)
    ]
    index = {site: i for i, site in enumerate(sites)}
    covariance = defaultdict(int)
    for (lane_a, offset_a), a in STRIP_SYMBOL.items():
        for (lane_b, offset_b), b in STRIP_SYMBOL.items():
            covariance[lane_a - lane_b, offset_a - offset_b] += a * b

    # Ordering offsets first leaves only two neighboring offsets on either side.
    bandwidth = 16
    rows = [[0.0] * (bandwidth + 1) for _ in sites]
    for i, (lane, offset) in enumerate(sites):
        for (dl, dr), value in covariance.items():
            j = index.get((lane - dl, offset - dr), -1)
            if 0 <= j <= i:
                assert i - j <= bandwidth
                rows[i][i - j] = value

    for i, row in enumerate(rows):
        left = max(0, i - bandwidth)
        for j in range(left, i):
            correction = sum(row[i - h] * rows[j][j - h] for h in range(left, j))
            row[i - j] = (row[i - j] - correction) / rows[j][0]
        row[0] = sqrt(row[0] - sum(x * x for x in row[1:]))

    center = index[0, 0]
    solution = [0.0] * len(sites)
    for i in range(center, len(sites)):
        correction = sum(rows[i][j] * solution[i - j] for j in range(1, min(i, bandwidth) + 1))
        solution[i] = ((i == center) - correction) / rows[i][0]
    for i in reversed(range(len(sites))):
        right = min(len(sites) - i - 1, bandwidth)
        correction = sum(rows[i + j][j] * solution[i + j] for j in range(1, right + 1))
        solution[i] = (solution[i] - correction) / rows[i][0]
    return {site: round(SCALE * entry / solution[center]) for site, entry in zip(sites, solution)}


def strip_certificate(edge):
    candidate = strip_candidate(edge)
    assert candidate[0, 0] == SCALE
    product = defaultdict(int)
    for (lane, offset), b in candidate.items():
        for (dl, dr), value in STRIP_SYMBOL.items():
            product[lane + dl, offset + dr] += value * b
    energy = sum(value * value for value in product.values())
    if edge == -8:
        assert energy < 2 * SCALE**2
        return energy
    assert edge == -9
    correlations = defaultdict(int)
    for (lane, offset), y in product.items():
        for (dl, dr), value in STRIP_SYMBOL.items():
            site = (lane - dl, offset - dr)
            if allowed(*site, edge):
                correlations[site] += value * y
    central = correlations.pop((0, 0))
    residual_squared = sum(value * value for value in correlations.values())
    assert lower_certificate(energy, central, residual_squared, 2000)
    return energy


def finite_certificates(q):
    """Propose the adjacent indices by Levinson recursion, then verify both exactly."""
    symbol = {0: 1, q - 1: -1, q: -1, q + 1: -1, 2 * q: 1}
    covariance = defaultdict(int)
    for t, a in symbol.items():
        for u, b in symbol.items():
            if t >= u:
                covariance[t - u] += a * b
    predictor = [1.0]
    variance = covariance[0]
    for order in range(1, 8 * q):
        cross = sum(value * predictor[order - lag] for lag, value in covariance.items() if 0 < lag <= order)
        reflection = -cross / variance
        next_predictor = [1.0] + [
            predictor[i] + reflection * predictor[order - i] for i in range(1, order)
        ] + [reflection]
        variance *= 1 - reflection**2
        if variance <= 2:
            break
        predictor = next_predictor
    else:
        raise ArithmeticError(f"no crossing candidate for q={q}")

    for proposal, upper in ((predictor, False), (next_predictor, True)):
        candidate = [round(a * SCALE) for a in proposal]
        assert candidate[0] == SCALE
        k = len(candidate)
        product = [0] * (k + 2 * q)
        for j, b in enumerate(candidate):
            for i, a in symbol.items():
                product[i + j] += a * b
        energy = sum(value * value for value in product)
        if upper:
            assert energy < 2 * SCALE**2
        else:
            correlations = [sum(a * product[i + j] for i, a in symbol.items()) for j in range(k)]
            residual_squared = sum(value * value for value in correlations[1:])
            norm_bound = 2 * sum(4**j for j in range((k - 1) // (q - 1) + 1))
            assert lower_certificate(energy, correlations[0], residual_squared, norm_bound)
    return len(next_predictor)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    for edge in (-9, -8):
        energy = strip_certificate(edge)
        print(f"strip {edge:+d}, witness energy {energy / SCALE**2:.12f}, certified")
    exceptions = {}
    checked = 0
    for q in range(7, 263):
        prime = all(q % divisor for divisor in range(2, isqrt(q) + 1))
        if prime or q >= 36:
            k = finite_certificates(q)
            if q >= 36:
                assert k == 6 * q - 8
            if prime:
                checked += 1
                if k != 6 * q - 8:
                    exceptions[q] = k
    assert checked == 52
    assert exceptions == {7: 46, 11: 55, 13: 77, 17: 93, 19: 113, 23: 129, 29: 167}
    print(f"checked {checked} smaller primes, exceptional first indices {exceptions}")
    print("verified every integer index from 36 through 262")
