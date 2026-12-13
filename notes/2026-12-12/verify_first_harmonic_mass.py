"""Compare cycle Fourier sums, the pair kernel, and the polynomial bound."""

from mpmath import mp

mp.dps = 55
TOL = mp.mpf("1e-45")


def binary_counts(p, x, width):
    counts = [1] + [0] * (p - 1)
    power = 1
    for _ in range(width):
        counts = [a + counts[(i - power) % p] for i, a in enumerate(counts)]
        power = power * x % p
    return counts


def verify_law(counts):
    p = len(counts)
    total = sum(counts)
    pairs = [sum(c * counts[(i - j) % p] for i, c in enumerate(counts))
             for j in range(p)]
    rho = mp.mpf(pairs[0]) / total**2
    cosines = [mp.cospi(mp.mpf(2 * j) / p) for j in range(p)]
    angles = [mp.sinpi(mp.mpf(j) / p)**2 for j in range(p)]
    intensity = [sum(c * cosines[(a * j) % p] for j, c in enumerate(pairs))
                 / total**2 for a in range(p)]
    n_eff = (total**2 + pairs[0] - 1) // pairs[0]
    checks = 0
    for s in (mp.mpf(1) / 5, mp.mpf(1), 1 / rho, 3 / rho):
        r = s / (1 + s)
        mass = []
        for h in range(1, p):
            abel = sum(r**k * intensity[k * h % p] for k in range(1, p + 1)) / (1 - r**p)
            kernel = sum(c * (1 + 2 * s) / (1 + 4 * s * (1 + s) * angles[h * j % p])
                         for j, c in enumerate(pairs)) / total**2
            assert abs(kernel - (1 + 2 * abel)) < TOL
            assert abel + TOL >= s * rho - (1 - rho) / 2
            for n in {2, 3, n_eff, p}:
                if n == 1:
                    assert abs(abel - s) < TOL
                    continue
                b = (r + 1 / r) / 2
                q_value = (mp.chebyt(n, b) - 1) / (b - 1)
                correction = (rho - mp.mpf(1) / n) * (1 + 2 * s) * n**2 / (2 * q_value)
                assert abel + TOL >= r**n / (1 - r**n) + correction
            mass.append(abel)
            checks += 1
        f = (p * rho - 1) / (p - 1)
        mean = sum(mass) / (p - 1)
        assert abs(mean - (f * s + (1 - f) * r**p / (1 - r**p))) < TOL
        assert mean <= s * rho + TOL
    return checks


def main():
    checks = 0
    for p in (2, 3, 5, 7, 11, 17):
        laws = [[1] * p, [1] + [0] * (p - 1), list(range(1, p + 1))]
        laws.extend(binary_counts(p, x, p.bit_length()) for x in range(p))
        for counts in laws:
            checks += verify_law(counts)
    print(f"{checks} dilation/scale cases passed at {mp.dps} decimal digits.")


if __name__ == "__main__":
    main()
