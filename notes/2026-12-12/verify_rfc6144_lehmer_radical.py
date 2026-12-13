"""Check the four roots and the original subset-sum bound at RFC 3526 group 17."""

from flint import arb, ctx, fmpz_mod_poly_ctx, fmpz_poly

from verify_lehmer_radical_annulus import verify


def main():
    ctx.prec = 6330
    integer_part = (arb.pi() * (1 << 6014)).floor().unique_fmpz()
    assert integer_part is not None
    prime = (1 << 6144) - (1 << 6080) - 1 + ((int(integer_part) + 929484) << 64)
    width = prime.bit_length() - 1
    assert width == 6143

    lehmer = fmpz_poly([1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1])
    ring = fmpz_mod_poly_ctx(prime)
    variable = ring.gen()
    reduced = ring(lehmer.coeffs())
    squares = reduced.gcd(variable.pow_mod((prime - 1) // 2, reduced) - 1)
    assert squares.degree() == 2 and squares(1) != 0 and squares(0) != 0
    # The exponent divides p-1, so the gcd consists of distinct linear factors.
    # Both square roots of either root have order at least (p-1)/2 at this safe prime.
    print("Two roots of the degree-ten polynomial are nonzero squares.")
    print("Four roots of the degree-twenty polynomial, each of order at least (p-1)/2.")

    ctx.prec = 256
    verify(width, radical=2, native_sign=1, required_abundance=True)


if __name__ == "__main__":
    main()
