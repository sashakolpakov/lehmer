"""Verify singleton identities and isolate the critical center for Lehmer's number."""

from flint import arb, ctx, fmpz_poly


def main():
    ctx.prec = 160
    t = fmpz_poly([0, 1])
    inverse_plastic = t**3 + t**2 - 1
    for center, first_site, second_site in [(2, 8, 2), (3, 13, 1), (4, 13, 0)]:
        defect = t * (center - t**first_site) - (center - t**second_site)
        assert defect % inverse_plastic == 0

    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    roots = [z for z, multiplicity in lehmer.complex_roots() if multiplicity == 1]
    assert len(roots) == 10
    contracting, = [z.real for z in roots if z.imag == 0 and 0 < z.real < 1]
    neutral = [z for z in roots if z.imag > 0]
    assert len(neutral) == 4
    distances = [abs(contracting - z) for z in neutral]
    maximum, = [v for i, v in enumerate(distances)
                if all(j == i or v > w for j, w in enumerate(distances))]
    critical_center = (1 + contracting) / maximum
    assert arb("1.01438535712771885") < critical_center < arb("1.01438535712771886")
    print("Three singleton identities verified. Critical center:", critical_center)


if __name__ == "__main__":
    main()
