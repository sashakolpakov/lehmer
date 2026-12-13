"""Certify the two-variable Mahler lower bound and the binary exponent using python-flint."""

from flint import acb, acb_poly, arb, ctx


def mahler_lower_bound(sample_count):
    # Sample x^N = -1, pairing complex conjugates.
    total = arb(0)
    for index in range(sample_count // 2):
        x = acb(arb(2 * index + 1) / sample_count).exp_pi_i()
        leading = x**3 * (1 + x)
        fiber = acb_poly([1 + x, 1 + x - x**3, 0, -x + x**3 + x**4, leading])
        log_measure = abs(leading).log()
        roots = fiber.roots(tol=1e-14)
        assert len(roots) == 4
        for root in roots:
            log_measure += abs(root).max(arb(1)).log()
        total += log_measure
    return (2 * total - 4 * arb(2).log()) / sample_count


def check_eight_term_candidates():
    directions = [(1, 0), (2, 1), (1, 2), (0, 1),
                  (-1, 0), (-2, -1), (-1, -2), (0, -1)]
    face_roots = [-1, 1, 1, -1, -1, 1, 1, -1]
    residues = []
    for horizontal in (1, 2):
        for vertical in (1, 2):
            lengths = [horizontal, 1, 1, vertical] * 2
            x = y = value = 0
            sign = 1
            for (dx, dy), length, root in zip(directions, lengths, face_roots):
                value += sign * pow(2, x + y, 7)
                x += dx * length
                y += dy * length
                sign *= -(root**length)
            assert (x, y, sign) == (0, 0, 1)
            residues.append(value % 7)
    assert residues == [2, 5, 5, 2]
    host_at_two = 1 + 2 + (1 + 2 - 2**3) * 2 + (-2 + 2**3 + 2**4) * 2**3 + (2**3 + 2**4) * 2**4
    assert host_at_two % 7 == 0
    return residues


if __name__ == "__main__":
    ctx.prec = 128
    lower = mahler_lower_bound(4096)
    assert lower > arb("0.3111")
    exponents = [20, 19, 16, 15, 13, 7, 5, 4, 1]
    upper_c = arb("1.724")
    trial = (-upper_c / 4).exp()
    assert sum(trial**power for power in exponents) < 1
    h = 1 / (3 + (160 * upper_c / lower).sqrt())
    u = (1 - (-2 * h).exp()).sqrt()
    exponent = (u * u.atanh() - h) / arb(2).log()
    assert exponent > arb("0.043")
    assert lower / (16 * upper_c) > arb("0.011")
    print("Certified lower bounds for log M(F), binary exponent, and exterior fraction")
    print(lower, exponent, lower / (16 * upper_c), sep="\n")
    print("Eight-term candidate residues modulo seven", check_eight_term_candidates())
