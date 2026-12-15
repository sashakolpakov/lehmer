# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Certify degree cutoffs using confluent Vandermonde blocks and Arb."""

from math import comb, factorial, isqrt

from flint import arb, ctx


ctx.prec = 150
PRIMES = [n for n in range(2, 180) if all(n % i for i in range(2, isqrt(n)+1))]
LOW = {1: 12, 5: 1, 7: 1, 11: 2, 13: 2, 17: 2, 19: 2, 23: 1, 29: 1, 31: 1}
OCTIC = arb(6699930380939695) / 3764070142747764
DECIC = arb(29968795561458211947615) / 20148679502331732000352
TAU = arb(64)


def majorants(multiplicities):
    count = sum(multiplicities.values())
    degree_sum = sum(p*m for p, m in multiplicities.items())
    squares = sum(m*m for m in multiplicities.values())
    fermat = 2*multiplicities[1]*sum(
        m*arb(p).log() for p, m in multiplicities.items() if p != 1
    )
    volumes = sum(
        arb((2*i+1)*(factorial(i)*comb(2*i, i))**2).log()
        for m in multiplicities.values() for i in range(m)
    )
    return count, 2*count*degree_sum, squares, fermat+volumes


def height(bound, degree_upper, log_discriminant):
    count, denominator, squares, nonarch = bound
    return (nonarch + squares*(log_discriminant-arb(count*degree_upper).log()))/denominator


def radial_gain(multiplicities, d, h):
    count = sum(multiplicities.values())
    n = d*count
    loss = arb(0)
    for j, m in multiplicities.items():
        gram = sum((arb(factorial(i)**2*comb(n+i, 2*i+1))/factorial(2*i)).log()
                   for i in range(m))
        gap = gram + m*m*(-(-2*j*h).expm1()).log()
        if gap > 0:
            loss += gap
    return loss/(n*sum(j*m for j,m in multiplicities.items()))


def odlyzko(d):
    return arb("3.108") - arb("8.6")/arb(d).root(3)**2


def critical_weight(d):
    u = arb(d).log()
    return (u/(TAU+u.log()))**3


def main():
    cubic = arb(27)*OCTIC.log()
    smooth = arb(10).log()**3*DECIC.log()
    critical = critical_weight(10)*DECIC.log()
    assert cubic < arb("15.569") and smooth < arb("4.848")
    assert arb(64)*DECIC.log() > cubic
    assert arb(8).log()**3*OCTIC.log() > smooth
    assert critical_weight(8)*OCTIC.log() > critical
    assert arb(10)*DECIC.log() < arb(8)*OCTIC.log()
    for d, minimum in ((12, arb("1.22")), (14, arb(7)/6)):
        assert 2*minimum.log()*arb(d).log()**3 > smooth
        assert 2*minimum.log()*critical_weight(d) > critical
        assert 2*minimum.log()*d > arb(10)*DECIC.log()
        assert 2*minimum.log()*64 > cubic

    profiles = [(9, 13), (9, 15), (9, 16), (9, 18), (9, 19), (10, 22), (10, 24),
                (10, 26), (10, 26), (10, 26), (10, 26)]
    low_profile = majorants(LOW)
    bounds = [majorants({1:k, **dict.fromkeys(PRIMES[:s], 1)}) for k,s in profiles]
    for d in range(56, 8193, 2):
        n = (d-1).bit_length()
        if d <= 64:
            h = height(low_profile, d, arb("14.39").log())
        else:
            h = max(height(bounds[n-7], d, odlyzko(d)),
                    height(low_profile, d, odlyzko(d)))
        assert 2*h*n**3 > cubic
        assert 2*h*d > 10*DECIC.log()
        assert 2*h*arb(d).log()**3 > smooth
        assert 2*h*critical_weight(d) > critical
        binary = -(-2*h).expm1()/2
        assert arb(d).log()**3*binary > arb("1.983")
        assert critical_weight(d)*binary > arb("1.983")/(TAU+arb(10).log().log())**3
    loglog = arb(8192).log().log()
    assert (loglog/arb(2).log())**3/2 > cubic
    assert loglog**3/2 > smooth
    assert (loglog/(TAU+loglog))**3/2 > critical
    assert 4*8192/arb(3*8192).log()**3 > 10*DECIC.log()
    # The explicit Dobrowolski lower bound itself decreases past this degree.
    assert (loglog/arb(8192).log())**3/4 < arb(".02")
    assert (loglog/(TAU+loglog))**3/(4*arb("1.04")) > arb("1.983")/(TAU+arb(10).log().log())**3
    assert (loglog**3/(4*arb("1.04"))) > arb("1.983")
    # Cut off the polynomial degree search for the unlogged dyadic weight.
    raw = 27*(OCTIC-1)
    assert 64*(DECIC-1) > raw
    assert 64*((arb(7)/6)**2-1) > raw
    six = {1:17, 5:1, 7:2, 11:3, 13:3, 17:3, 19:3, 23:2, 29:1, 31:1}
    fixed_six = majorants(six)
    sixth_threshold = (1+raw/216).log()/2
    for d in range(56, 65, 2):
        assert height(fixed_six, d, arb(26).log())+radial_gain(six, d, sixth_threshold) > sixth_threshold
    seven = {1:22, 5:1, 7:3, 11:4, 13:4, 17:4, 19:4, 23:3, 29:2, 31:2, 37:1}
    fixed = majorants(seven)
    threshold = (1+raw/7**3).log()/2
    for d in range(66, 129, 2):
        rd = max((arb(x) for a,x in [(56,"14.39"), (64,"14.91"), (80,"15.73"),
                               (100,"16.48"), (120,"17.05")] if a <= d))
        base = height(fixed, d, rd.log())
        assert base+radial_gain(seven, d, threshold) > threshold
    for n in range(8, 18):
        h = height(bounds[n-7], 2**n, odlyzko(2**(n-1)))
        assert n**3*(2*h).expm1() > raw
    assert (arb(2**17).log().log()/arb(2).log())**3/2 > raw
    print("Only degrees 56, 58, 60, 62, 64 can improve the octic for the unlogged dyadic weight.")
    print("Certified the Gram minima at linear, cubic logarithmic and critical weights.")
    print("Certified the height bounds for the smooth and critical binary comparisons.")


if __name__ == "__main__":
    main()
