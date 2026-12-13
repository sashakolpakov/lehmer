"""Certify the plastic-cubic annulus at both published 8192-bit safe primes."""

from flint import arb, ctx, fmpz_mat, fmpz_mod_poly_ctx


def check_reduction(label, constant, offset, linear_factors):
    integer_part = (constant * (1 << 8062)).floor().unique_fmpz()
    assert integer_part is not None
    prime = (1 << 8192) - (1 << 8128) - 1 + ((int(integer_part) + offset) << 64)
    assert prime.bit_length() == 8192
    ring = fmpz_mod_poly_ctx(prime)
    variable = ring.gen()
    cubic = variable**3 - variable - 1
    split_part = cubic.gcd(variable.pow_mod(prime, cubic) - variable)
    assert split_part.degree() == linear_factors
    print(f"{label}: {linear_factors} plastic-cubic roots")
    # The RFC safe-prime properties are inputs. No root is 1 or -1.
    if linear_factors == 1:
        root = int(-split_part[0] / split_part[1])
        assert (root**3 - root - 1) % prime == 0
        assert 1 < root < prime - 1 and pow(root, (prime - 1) // 2, prime) == 1
        digits = format(root, "x")
        print(f"Unique root in hexadecimal: {digits[:20]}...{digits[-20:]}")


def gram_bounds(n):
    shift = fmpz_mat([[0, 1, 0], [0, 0, 1], [1, 1, 0]])
    identity = fmpz_mat([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    first = fmpz_mat([[1, 0, 0], [0, 0, 0], [0, 0, 0]])
    gram = fmpz_mat(3, 3)
    transpose = shift.transpose()
    for _ in range(n):
        gram = transpose * gram * shift + first
    binomial = shift + identity
    pulled_back = binomial.transpose() * gram * binomial
    scale = 10**8
    roots = []
    for left in (29665195, 62375242, 540431358):
        right = left + 1
        left_value = (scale * pulled_back - left * gram).det()
        right_value = (scale * pulled_back - right * gram).det()
        assert left_value * right_value < 0
        roots.append(arb(left).union(arb(right)) / scale)
    return arb(gram.det()).sqrt(), roots


def retention_bound(eigenvalues, inner, margin):
    small, large, axial = eigenvalues
    angular_bins, height_bins = 16, 256
    total = arb(0)
    for j in range(angular_bins):
        theta = arb.pi() * arb(j).union(arb(j + 1)) / (2 * angular_bins)
        transverse = small + (large - small) * theta.cos()**2
        for i in range(height_bins):
            height = arb(i).union(arb(i + 1)) / height_bins
            squared = transverse + (axial - transverse) * height**2
            factor = 1 / (squared * squared.sqrt())
            lower = (inner + margin)**3 * factor.max(arb(1))
            upper = (1 - margin)**3 * factor.min(arb(1))
            total += (upper - lower).max(arb(0)).lower()
    enlarged = (1 + margin)**3 - (inner - margin)**3
    return total / (angular_bins * height_bins * enlarged)


def main():
    ctx.prec = 8350
    check_reduction("RFC 3526 group 18", arb.pi(), 4743158, 3)
    check_reduction("RFC 7919 ffdhe8192", arb(1).exp(), 10965728, 1)

    ctx.prec = 128
    n = 8191
    min_prime = arb(2)**n
    energy = (-arb(n).sqrt()).exp()
    radius = energy.sqrt() / arb.pi()
    inner = 1 / arb(2).sqrt()
    margin = arb(1) / 10**6
    determinant, eigenvalues = gram_bounds(n)
    assert eigenvalues[-1].sqrt() < 3

    # det(Lambda_scaled) <= determinant / (min_prime * radius**3).
    mesh = 21 * (determinant / (min_prime * radius**3)).root(3)
    assert mesh < (-arb(1075)).exp()
    assert 3 * mesh < margin / 2 and 2 * energy + mesh < margin
    assert (inner + margin / 2)**2 * (1 - 2 * energy) > arb(1) / 2
    assert 3 * energy.sqrt() / 2 < 1 and 2 * radius < arb(1) / 2
    lower_volume = (4 * arb.pi() / 3) * ((1 - margin)**3 - (inner + margin)**3)
    abundance = lower_volume * min_prime**(arb(7) / 16) * radius**3 / determinant
    retention = retention_bound(eigenvalues, inner, margin)
    assert abundance.log() > arb("42.48") and retention > arb("0.21926")

    # Ordinary support is preserved, and the native gaps between sums are <=1.
    lower = arb("1.324717957244745")
    upper = arb("1.324717957244747")
    assert lower**3 - lower - 1 < 0 < upper**3 - upper - 1
    plastic = lower.union(upper)
    assert n**3 * plastic**(n - 1) < min_prime
    support = 1 + (plastic**n - 1) / (plastic - 1)
    assert support > arb(2)**3324
    print("Lower bound for log(|A| / p^(9/16)):", abundance.log())
    print("Finite annular retention lower bound:", retention)
    print("Lower bound for log2 of ordinary support:", support.log() / arb(2).log())


if __name__ == "__main__":
    main()
