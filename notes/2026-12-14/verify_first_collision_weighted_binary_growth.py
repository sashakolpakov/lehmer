# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Verify the height comparisons for the sharp first-collision bound."""

from flint import arb, ctx

from verify_confluent_logarithmic_degree_cutoff import LOW, PRIMES, height, majorants, odlyzko


ctx.prec = 160
SHIFT = arb(8)
TRIAL = arb("1.983")
LOG_TEN = arb(10).log()


def weight(d):
    log_d = arb(d).log()
    return (log_d * (SHIFT + LOG_TEN.log()) / (SHIFT + log_d.log())) ** 3


def atom_exponent(measure):
    delta = (1 - 1 / measure**2).sqrt()
    return delta * delta.atanh() - measure.log()


def main():
    def lehmer(z):
        return z**10 + z**9 - z**7 - z**6 - z**5 - z**4 - z**3 + z + 1

    def octic(z):
        return z**8 - z**5 - z**4 - z**3 + 1

    l_lo, l_hi = arb("1.17628081825991"), arb("1.17628081825993")
    o_lo, o_hi = arb("1.28063"), arb("1.28065")
    assert lehmer(l_lo) < 0 < lehmer(l_hi) and octic(o_lo) < 0 < octic(o_hi)
    assert l_hi.log() * LOG_TEN**3 < TRIAL
    assert atom_exponent(arb("1.3")) * arb(8).log()**3 > TRIAL
    assert atom_exponent(arb("1.355")) > o_hi.log()
    assert o_lo.log() * arb(8).log()**3 > TRIAL
    assert atom_exponent(arb("1.21")) > l_hi.log()
    assert atom_exponent(arb(7)/6) * weight(12) > TRIAL

    # The small-degree profile uses the unconditional root discriminant.
    low = majorants(LOW)
    profiles = [(9, 13), (9, 15), (9, 16), (9, 18), (9, 19), (10, 22), (10, 24)]
    regular = [majorants({1: k, **dict.fromkeys(PRIMES[:s], 1)}) for k, s in profiles]
    for d in range(56, 8193, 2):
        if d <= 64:
            h = height(low, d, arb("14.39").log())
        else:
            h = max(height(low, d, odlyzko(d)),
                    height(regular[(d - 1).bit_length() - 7], d, odlyzko(d)))
        assert -(-2*h).expm1()/2 * weight(d) > TRIAL

    # A single choice of powers suffices on each of the last three dyads.
    later = majorants({1: 11, **dict.fromkeys(PRIMES[:30], 1)})
    for d in (8192, 16384, 32768):
        h = height(later, 2*d, odlyzko(d))
        assert -(-2*h).expm1()/2 * weight(d) > TRIAL
    t = arb(65536).log().log()
    assert (t / arb(65536).log())**3 / 4 < arb(".02")
    assert (t*(SHIFT + LOG_TEN.log())/(SHIFT + t))**3 / arb("4.16") > TRIAL
    print("Certified both small-degree winners and the binary growth bound from degree 56 onward.")


if __name__ == "__main__":
    main()
