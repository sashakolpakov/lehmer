"""Finite energy-annulus bounds conditional on a root of P_L(sign * X^q).

Take n = floor(log_2(p)) via --width. The estimates apply to every root of
the specified polynomial at that width. Existence and order are separate checks.
"""

from argparse import ArgumentParser
from math import factorial, gcd

from flint import arb, ctx, fmpz_mat, fmpz_poly


def power_and_gram(shift, first, width):
    """Return U^n and sum_{i<n} (U^i)^t first U^i by doubling."""
    dimension = shift.nrows()
    if width == 0:
        return shift**0, fmpz_mat(dimension, dimension)
    power, gram = power_and_gram(shift, first, width // 2)
    gram += power.transpose() * gram * power
    power = power * power
    if width % 2:
        gram += power.transpose() * first * power
        power = power * shift
    return power, gram


def certify_traces(shift, poly, radical, shift_bound, cutoff, mesh, inner, slack):
    """Enclose the normalized shell mean and its polarized energy moments."""
    d = poly.degree()
    shell_volume = 1 - inner**d
    radial_integral = arb(d) / (d + 2) * (1 - inner**(d + 2))
    shell_mean = radial_integral / shell_volume
    boundary = ((1 + slack)**d - (1 - slack)**d
                + (inner + slack)**d - (inner - slack)**d)
    assert (1 + slack)**d < 2
    # A cell and its center are in the ball of radius 2, so that the
    # normalized integral of the squared-radius error is bounded as below.
    radial_error = 4 * boundary + 2 * (16 * cutoff / 3 + 4 * mesh)
    mean_error = (radial_error + shell_mean * boundary) / (shell_volume - boundary)
    mean_interval = shell_mean + arb(0, mean_error.upper())
    for neighbor in (d - 1, d + 1):
        neighbor_mean = (arb(neighbor) / (neighbor + 2)
                         * (1 - inner**(neighbor + 2)) / (1 - inner**neighbor))
        midpoint = (neighbor_mean + shell_mean) / 2
        assert midpoint < mean_interval if neighbor < d else mean_interval < midpoint
    traces = []
    lag_gcd = 0
    worst_error = arb(0)
    for lag in range(1, d + 1):
        power = shift**lag
        trace = int(sum(power[i, i] for i in range(d)))
        operator_bound = shift_bound**lag
        polar_error = (4 * operator_bound * boundary
                       + 2 * (cutoff * (2 * (1 + operator_bound))**4 / 6
                              + 4 * operator_bound * mesh))
        error = (d * polar_error + abs(trace) * radial_error) / (radial_integral - radial_error)
        estimate = arb(trace) + arb(0, error.upper())
        assert (estimate + arb(1) / 2).floor().unique_fmpz() == trace
        traces.append(trace)
        if trace:
            lag_gcd = gcd(lag_gcd, lag)
        worst_error = worst_error.max(error)
    assert lag_gcd == radical
    coefficients = [1]
    for j in range(1, d + 1):
        total = -sum(coefficients[j - i] * traces[i - 1] for i in range(1, j + 1))
        assert total % j == 0
        coefficients.append(total // j)
    assert fmpz_poly(coefficients[::-1]) == poly
    print(f"Degree-{d} normalized shell mean:", mean_interval.str(30))
    print("Rounded power traces:", traces)
    print("Uniform absolute trace error <", worst_error.upper())


def certify_support(n, radical, lehmer, dimension):
    """Prove exact transfer and a product of ordinary real-line span bounds."""
    # P_L(t) = t^5 Q(t + t^(-1)). Four roots of Q in (-2,2) give
    # unit-circle pairs. The single remaining root >2 gives lambda, lambda^-1.
    reduced = fmpz_poly([3, 4, -5, -5, 1, 1])
    variable = fmpz_poly([0, 1])
    reconstructed = sum(reduced[i] * (variable**2 + 1)**i * variable**(5 - i)
                        for i in range(6))
    assert reconstructed == lehmer
    for left in (-8, -6, -3, 3, 8):
        assert reduced(arb(left) / 4) * reduced(arb(left + 1) / 4) < 0
    lower, upper = arb("1.176280818259917"), arb("1.176280818259918")
    assert lehmer(lower) < 0 < lehmer(upper)
    expanding = lower.union(upper)
    assert arb(n)**dimension * expanding**(n - 1) < arb(2)**n
    lane_product = arb(1)
    for lane in range(radical):
        width = (n + radical - 1 - lane) // radical
        # Uniform sign reversal at alternate sites is a translation of support.
        # The two copies in each new ordinary binary step leave gaps at most one.
        lane_product *= 1 + (expanding**width - 1) / (expanding - 1)
    print("log2 of ordinary lane-product support lower bound:", lane_product.log() / arb(2).log())
    if n == 6143 and radical == 2:
        assert lane_product > arb(2)**1443


def verify(n, radical, native_sign, required_abundance):
    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    poly = lehmer(fmpz_poly([0] * radical + [native_sign]))
    print(f"n = {n}, radical = {radical}, native sign = {native_sign:+d}")
    assert poly.factor() == (1, [(poly, 1)])
    d = poly.degree()
    shift = fmpz_mat(d, d)
    for i in range(d - 1):
        shift[i, i + 1] = 1
    for i in range(d):
        shift[d - 1, i] = -poly[i]
    assert shift.charpoly() == poly
    first = fmpz_mat(d, d)
    first[0, 0] = 1
    _, gram = power_and_gram(shift, first, n)
    gram_det = gram.det()
    assert gram_det > 0
    identity = shift**0
    # Sylvester's criterion proves ||G^(1/2) U G^(-1/2)|| < 3/2.
    shift_bound = arb(3) / 2
    difference = 9 * gram - 4 * shift.transpose() * gram * shift
    for k in range(1, d + 1):
        leading = fmpz_mat([[difference[i, j] for j in range(k)] for i in range(k)])
        assert leading.det() > 0

    prime_lower = arb(2)**n
    cutoff = (-arb(n).sqrt()).exp()
    radius = cutoff.sqrt() / arb.pi()
    inner = 1 / arb(2).sqrt()
    omega = arb.pi()**(d // 2) / factorial(d // 2)
    determinant = arb(gram_det).sqrt()
    normalized_covolume = determinant / (prime_lower * radius**d)
    # Minkowski's first bound 2*(covolume/omega)^(1/d) and the first d iterates.
    mesh = ((shift_bound**d - 1) / (shift_bound - 1)
            * (normalized_covolume / omega).root(d))
    slack = 20 * mesh + 100 * cutoff + arb(10)**-30
    assert (sum(abs(poly[i]) for i in range(d + 1)) * cutoff.sqrt() / 2) < 1
    # The first bound makes every passing source quadratic norm < 2.
    assert arb.pi() / 2 < 2 and 4 * radius < arb(1) / 2
    # A normalized source of norm <2 has binomial-image norm <6.
    # For either passing energy, E/b >= norm^2*(1 - 36*cutoff/3).
    assert 12 * cutoff < 1
    outer_radius = 1 / (1 - 12 * cutoff).sqrt()
    assert outer_radius + 3 * mesh < 1 + slack
    assert mesh < slack / 2
    assert (inner + slack / 2)**2 * (1 - 2 * cutoff) > arb(1) / 2
    shell_volume = (1 - slack)**d - (inner + slack)**d
    abundance = omega * shell_volume * prime_lower**(arb(7) / 16) * radius**d / determinant
    print("log(sqrt(det G)):", determinant.log())
    print("log(mesh upper bound):", mesh.log())
    print("log(|A| / p^(9/16)) lower bound:", abundance.log())
    if required_abundance:
        assert abundance > 1
    if n == 6143 and radical == 2:
        assert abundance.log() > arb("9.71849")
    for binomial_sign in (1, -1):
        binomial = identity + binomial_sign * shift
        numerator = gram + 2 * binomial.transpose() * gram * binomial
        ratio = arb(numerator.det()) / (arb(3)**d * arb(gram_det))
        ellipsoid_ratio = 1 / ratio.sqrt()
        retention = (1 + slack)**d * ellipsoid_ratio / shell_volume
        print(f"Same-annulus retention upper bound at binomial sign {binomial_sign:+d}:", retention)
        assert retention < arb(1) / 5
        if n == 6143 and radical == 2 and native_sign == 1:
            assert retention < arb("0.044380")
    certify_traces(shift, poly, radical, shift_bound, cutoff, mesh, inner, slack)
    certify_support(n, radical, lehmer, d)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--width", type=int, default=6143, help="floor(log2(p))")
    parser.add_argument("--radical", type=int, choices=(2, 3), default=2)
    parser.add_argument("--native-sign", type=int, choices=(1, -1), default=1)
    parser.add_argument("--require-abundance", action="store_true",
                        help="require the lower bound for |A| / p^(9/16) to exceed 1")
    args = parser.parse_args()
    if args.width <= 10 * args.radical:
        parser.error("the width must exceed the lifted degree")
    ctx.prec = 256
    verify(args.width, args.radical, args.native_sign, args.require_abundance)


if __name__ == "__main__":
    main()
