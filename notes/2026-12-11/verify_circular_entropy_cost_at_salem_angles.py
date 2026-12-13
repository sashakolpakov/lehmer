"""Certify a lower Riemann sum for the binary-pair density exponent.

Run with python-flint. Floating-point numbers only choose trial tilts.
Every exponential-moment estimate and the final strict comparison use Arb.
"""

from math import pi, sin

from flint import arb, ctx


def main():
    ctx.prec = 128
    intervals = 1024
    total = arb(0)
    for j in range(intervals):
        trial_radius = sin(j * pi / (2 * intervals))
        trial_tilt = (2 * trial_radius - trial_radius**3) / (1 - trial_radius**2)
        tilt = arb(round(32 * trial_tilt)) / 32
        radius = (arb(j) * arb.pi() / (2 * intervals)).sin()
        total += tilt * radius - tilt.bessel_i(0).log()

    lower_sum = total / (2 * intervals)
    assert lower_sum > arb(45753) / 100000
    print(f"Certified lower sum for the circular rate integral: {lower_sum}")


if __name__ == "__main__":
    main()
