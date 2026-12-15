# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Verify the analytic constants using Arb. Run with uv run --script on this file."""

from math import factorial, isqrt

from flint import arb, ctx


ctx.prec = 192
LOG2 = arb(2).log()
TRIAL = arb("1.899")
KAPPA = arb("1.206")
CAP = TRIAL**2 / KAPPA
PRIMES = [p for p in range(2, 50) if all(p % j for j in range(2, isqrt(p)+1))]


def stationary_interval(c, v, lower, upper):
    def derivative_sign(x):
        return 2*x*x.tanh() - (2*x.cosh()).log() - c*LOG2/v

    lo, hi = arb(lower), arb(upper)
    assert derivative_sign(lo) < 0 < derivative_sign(hi)
    return lo.union(hi)


def signature_coefficient(c, v, x):
    return v*(c*LOG2/v + (2*x.cosh()).log())**2/x


def voutier(d, k, s):
    primes = PRIMES[:s]
    theta = sum(arb(p).log() for p in primes)
    discriminant = arb("3.108") - arb("8.6")/arb(d).root(3)**2
    factorials = sum(arb((2*i+1)*factorial(i)**2).log() for i in range(k))
    return (2*k*theta + (k*k+s)*(discriminant - arb(d*(k+s)).log()) + factorials)/(
        2*(k+s)*(k+sum(primes))
    )


def main():
    universal = stationary_interval(0, 1, ".74913", ".74916")
    assert signature_coefficient(0, 1, universal) > KAPPA
    four = stationary_interval(4, 4, "1.18673", "1.18675")
    assert signature_coefficient(4, 4, four)*arb("1.35").log() > TRIAL**2
    for d, m in [(8, "1.46"), (10, "1.36"), (12, "1.3"), (46, "1.23")]:
        assert d*arb(m).log() > CAP
    assert 4*6*LOG2*arb("1.25").log() > TRIAL**2
    assert (CAP/56).exp() < arb("1.055")
    assert CAP < arb("2.991")

    def lehmer(t):
        return t**10 + t**9 - t**7 - t**6 - t**5 - t**4 - t**3 + t + 1

    lo, hi = arb("1.17628081825991"), arb("1.17628081825993")
    assert lehmer(lo)*lehmer(hi) < 0
    h = lo.union(hi).log()
    x = stationary_interval(8, 2, "2.81633618", "2.81633621")
    width = 2*x/h
    assert arb("34.69299") < width < arb("34.69301")

    def score(t):
        t = arb(t)
        return (8*LOG2 + 2*(2*(t*h/2).cosh()).log())/t.sqrt()

    assert score(35) < TRIAL < score(34)
    assert arb("1.89895") < score(width) < arb("1.89896")
    for d in range(56, 156, 2):
        h = max(voutier(d, 6, 11), voutier(d, 7, 14))
        assert h > arb(".019")
        assert 4*(d-2)*LOG2*h > TRIAL**2
    for d in range(156, 700, 2):
        assert d*voutier(d, 7, 14) > CAP
    assert 1400/arb(2100).log()**3 > CAP
    assert TRIAL < 100*arb(".019")
    print("Certified the integer minimum at 35 and the continuous Salem minimizer.")
    print("A better stable polynomial requires 56 <= d <= 154, M < 1.055, t < 10000.")


if __name__ == "__main__":
    main()
