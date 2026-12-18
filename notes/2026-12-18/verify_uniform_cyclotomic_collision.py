"""Rational certificates for the two collision bounds on distinct roots of unity."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def ceil_div(a, b):
    return (a + b - 1) // b


def exp_lower(x):
    """Positive Taylor lower bound."""
    check(x >= 0, "nonnegative exponent")
    term = total = F(1)
    for j in range(1, 31):
        term *= F(x) / j
        total += term
    return total


@lru_cache(maxsize=None)
def reduced_log(x):
    """Bound log(x) on [1,2] using the atanh series and a geometric tail."""
    check(1 <= x <= 2, "reduced logarithm")
    y = F(x - 1) / (x + 1)
    lo = 2 * sum(y**i / i for i in range(1, 26, 2))
    return lo, lo + 2 * y**27 / (27 * (1 - y*y))


@lru_cache(maxsize=None)
def log_bounds(x):
    """Round both endpoints outwards to keep the moment sums small."""
    x = F(x)
    check(x > 0, "positive logarithm argument")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2)**k:
        k -= 1
    lo, hi = reduced_log(x / F(2)**k)
    a, b = reduced_log(2)
    scale = 10**14
    low = lo + min(k*a, k*b)
    high = hi + max(k*a, k*b)
    return F((low * scale) // 1, scale), F(-((-high * scale) // 1), scale)


PI_LO, PI_HI = F(333, 106), F(22, 7)


def theta_upper(z):
    return 1 + 2 / (exp_lower(z) * (1 - 1 / exp_lower(3*z)))


def first_moment_bound():
    """Bound the common prime majorant by outward integer rounding."""
    cutoff, scale = 100_000, 10**13
    prime = bytearray([1]) * (cutoff + 1)
    for p in range(2, isqrt(cutoff) + 1):
        if prime[p]:
            prime[p*p::p] = bytearray((cutoff-p*p)//p + 1)
    product, total, harmonic = scale, 0, 0
    for j in range(2, cutoff+1):
        harmonic += ceil_div(scale, j-1)
        if prime[j]:
            total += ceil_div(product, j*j)
            product += ceil_div(product*(harmonic-scale), j*scale)
    check(product == 56580840515166139, "product accumulator")
    check(total == 5814200419087, "sum accumulator")
    check(F(product, scale*cutoff) < F(57, 1000), "product at cutoff")
    check(F(total, scale) < F(582, 1000), "finite prime sum")

    # H_{q-1} - log q < gamma < H_500 - log 500.
    harmonic = sum(F(1, j) for j in range(1, 501))
    check(harmonic - log_bounds(500)[0] < F(58, 100), "Euler upper")
    check(harmonic - log_bounds(501)[1] > F(57, 100), "Euler lower")
    log_x = log_bounds(cutoff)[0]
    alpha = F(42, 100)
    check(1/log_x + alpha/log_x**2 < log_bounds(F(11, 10))[0], "prime product tail")
    check(1/log_x**2 < F(8, 1000), "reciprocal sum tail")
    bound = F(582, 1000) + F(57, 1000)*F(11, 10)*(1/alpha + F(8, 1000))
    check(bound < F(7318, 10000), "all prime sum")

    # The elementary bound z log theta(z) <= .585, split at 3/2.
    z = F(3, 2)
    check(2*z/(1-1/exp_lower(3*PI_LO**2/z)) < 4, "Poisson correction")
    check(PI_HI/(2*exp_lower(1)) + 4/exp_lower(PI_LO**2/z) < F(585, 1000),
          "small theta arguments")
    check(theta_upper(z) < z, "monotone theta envelope")
    check(theta_upper(z) < exp_lower(F(585, 1000)/z), "large theta arguments")
    check(theta_upper(2) < exp_lower(F(242, 1000)), "first prime")
    check(log_bounds(PI_LO)[0]/2 > F(572, 1000), "normalizing factor")
    loss = F(121, 1000) + F(585, 1000)*(F(7318, 10000)-F(1, 4))
    check(F(572, 1000)-loss > F(169, 1000), "first moment rate")


def exp_mean_upper(x):
    """Find a rational upper bound for exp(x) by testing logarithms."""
    low, high = 0, 20_000
    check(log_bounds(2)[0] >= x, "search range")
    while high-low > 1:
        mid = (high+low)//2
        if log_bounds(F(mid, 10_000))[0] >= x:
            high = mid
        else:
            low = mid
    return F(high, 10_000)


def envelope(exp_mean):
    return log_bounds(1 + (PI_HI*exp_mean)**2)[1]/4


def second_moment_bound():
    check(theta_upper(PI_LO)**4 < 2, "theta power at pi")
    first = sum(weight*log_bounds(theta_upper(z))[1] for weight, z in (
        (F(1, 2), F(2)), (F(1, 6), F(3, 2)),
        (F(1, 30), F(5, 4)), (F(1, 30), F(5, 3))))
    check(first < F(2083, 10000), "first three prime layers")
    mass, mean, variance, squares, cost = F(1), F(0), F(0), F(0), F(0)
    for q in range(2, 318):
        squares += log_bounds(F(q, q-1))[1]**2
        if any(q % d == 0 for d in range(2, isqrt(q)+1)):
            continue
        lower, upper = log_bounds(q)
        if q >= 7:
            b = exp_mean_upper(mean-lower)
            cost += mass/q * (envelope(b) + variance/8)
        variance += squares/(q-1) - (lower/(q-1))**2
        mean += upper/(q-1)
        mass *= F(q-1, q)

    check(cost < F(766, 10000), "finite variance sum")
    check(-F(57, 100)+1/(2*log_bounds(319)[0]) < log_bounds(F(5, 8))[0],
          "tail mean")
    tail = mass * (envelope(F(5, 8)) + (variance+1)/8)
    check(tail < F(574, 10000), "variance tail")
    check(F(572, 1000) - F(2083+766+574, 10000) > F(229, 1000),
          "second moment rate")


if __name__ == "__main__":
    first_moment_bound()
    second_moment_bound()
    print("Certified cyclotomic collision exponents 0.169 and 0.229.")
