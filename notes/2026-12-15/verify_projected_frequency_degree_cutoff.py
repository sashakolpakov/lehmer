"""Rational endpoint comparisons for the projected near-maximal frequency count."""

from fractions import Fraction


def squared_prefactor(degree):
    pi_upper = Fraction(355, 113)
    e_upper = Fraction(271829, 100000)
    return (Fraction(51, 50)**2 * (degree + 1)
            * (pi_upper * e_upper / (8 * degree))**degree)


def main():
    for width, ceiling in ((512, 48), (1024, 86)):
        threshold = Fraction(5, 6)**(2 * width)
        assert squared_prefactor(ceiling + 2) < threshold < squared_prefactor(ceiling)
        print(f"At width {width}, a count above (5/6)^a requires degree <= {ceiling}.")

    tau_upper = Fraction(117629, 100000)
    width = 860
    height_floors = {56: Fraction(3839, 100000)}
    height_floors.update(dict.fromkeys((58, 60, 62, 64), Fraction(3645, 100000)))
    height_floors.update(dict.fromkeys((66, 68), Fraction(1, 100)))
    height_floors[70] = Fraction(0)
    for degree, h in height_floors.items():
        measure_floor = 1 + h + h**2 / 2 + h**3 / 6
        assert measure_floor < tau_upper
        assert (squared_prefactor(degree) * tau_upper**(2 * width)
                < measure_floor**(2 * (width - degree - 1)))
    print("The degree ranges exclude a count above tau^(-a) for all widths 512 to 860.")


if __name__ == "__main__":
    main()
