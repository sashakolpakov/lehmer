"""Certify recovery of degree and Newton sums from the two RFC prime annuli.

The cubic roots in both prime fields are verified by verify_rfc8192_plastic_annulus.py.
This script encloses the actual shell statistics by scaling the Voronoi-cell
sums into volume integrals. It does not enumerate the prime-field characters.
"""

from flint import arb, ctx, fmpz_mat

from verify_rfc8192_plastic_annulus import gram_bounds


def normalized_shell_mean(degree, inner):
    return (arb(degree) / (degree + 2)
            * (1 - inner**(degree + 2)) / (1 - inner**degree))


def main():
    ctx.prec = 256
    n = 8191
    prime_lower = arb(2)**n
    cutoff = (-arb(n).sqrt()).exp()
    radius = cutoff.sqrt() / arb.pi()
    inner = 1 / arb(2).sqrt()
    shell_slack = arb(10)**-36
    norm_bound = arb(2)
    determinant, binomial_eigenvalues = gram_bounds(n)
    assert binomial_eigenvalues[-1].sqrt() < 3
    shift_bound = arb(4)  # ||T|| <= ||I + T|| + 1.
    mesh = 21 * (determinant / (prime_lower * radius**3)).root(3)
    assert mesh < (-arb(1075)).exp()
    assert mesh + 2 * cutoff < shell_slack and mesh < shell_slack / 2
    assert (inner + shell_slack / 2)**2 * (1 - 2 * cutoff) > arb(1) / 2
    assert 3 * cutoff.sqrt() / 2 < 1 and 2 * radius < arb(1) / 2
    assert 1 + shell_slack < norm_bound
    assert (1 + shell_slack)**3 < 2

    # All volumes and integrated moments below are divided by unit-ball volume.
    shell_volume = 1 - inner**3
    radial_integral = arb(3) / 5 * (1 - inner**5)
    boundary_volume = ((1 + shell_slack)**3 - (1 - shell_slack)**3
                       + (inner + shell_slack)**3 - (inner - shell_slack)**3)
    # U, the union of the cells whose centers pass, has normalized volume < 2.
    # Its symmetric difference from the round shell lies in the boundary strips.
    radial_error = (norm_bound**2 * boundary_volume
                    + 2 * (cutoff * norm_bound**4 / 3 + 2 * norm_bound * mesh))
    true_mean = radial_integral / shell_volume
    mean_error = ((radial_error + true_mean * boundary_volume)
                  / (shell_volume - boundary_volume))
    mean_interval = true_mean + arb(0, mean_error.upper())
    assert mean_error < arb("7e-35")
    g2 = normalized_shell_mean(2, inner)
    g4 = normalized_shell_mean(4, inner)
    # The function g(d) strictly increases; its closest neighbors to d=3 suffice.
    assert (g2 + true_mean) / 2 < mean_interval
    assert mean_interval < (true_mean + g4) / 2
    print("Normalized shell mean:", mean_interval.str(35))
    print("Absolute error from the 3D continuum mean <", mean_error.upper())

    shift = fmpz_mat([[0, 1, 0], [0, 0, 1], [1, 1, 0]])
    traces = []
    claimed_errors = [arb("9e-34"), arb("5e-33"), arb("3.1e-31")]
    for lag in range(1, 4):
        operator_bound = shift_bound**lag
        # For each sign the squared length is <= (R(1+||D||))^2.
        # The factor 1/6 in the combined error comes from 2*(1/3)/4.
        sine_error = cutoff * (norm_bound * (1 + operator_bound))**4 / 6
        linear_error = 2 * norm_bound * operator_bound * mesh
        polarization_error = (norm_bound**2 * operator_bound * boundary_volume
                              + 2 * (sine_error + linear_error))
        shift_power = shift**lag
        trace = int(sum(shift_power[i, i] for i in range(3)))
        traces.append(trace)
        error = ((3 * polarization_error + abs(trace) * radial_error)
                 / (radial_integral - radial_error))
        assert error < claimed_errors[lag - 1]
        trace_interval = arb(trace) + arb(0, error.upper())
        assert (trace_interval + arb(1) / 2).floor().unique_fmpz() == trace
        print(f"Absolute error from trace {trace} at lag {lag} <", error.upper())

    assert traces == [0, 2, 3]
    # Newton identities: j*c_j = -sum_{i=1}^j c_{j-i} * s_i.
    coefficients = [1]
    for j in range(1, 4):
        total = -sum(coefficients[j - i] * traces[i - 1] for i in range(1, j + 1))
        assert total % j == 0
        coefficients.append(total // j)
    assert coefficients == [1, 0, -1, -1]
    print("Recovered coefficients:", coefficients)


if __name__ == "__main__":
    main()
