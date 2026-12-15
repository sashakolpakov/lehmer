# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Check the signature, trace index, and endpoint resultant constraints at 1.0635."""

from collections import Counter
from functools import cache
from math import isqrt

from flint import arb, ctx

from verify_degree_56_weighted_rows import (
    CELLS, DEGREE, DIMENSION, KNOTS, POWER_SUM, PROFILE, grid_log_volume,
    height, log_discriminant, majorants, slope_cells, weighted_grams,
)


def real_prime_savings(gram, h):
    primes = [(sign*j, m) for j, m in PROFILE.items() if j > 1 for sign in (-1, 1)]
    diffs = Counter()
    for a, m in primes:
        for b, n in primes:
            if a < b:
                diffs[b-a] += 2*m*n
    total = sum(m for _, m in primes)
    slope_sum = sum(j*m for j, m in PROFILE.items() if j > 1)
    one_node = sum(gram(((0, m),)) for j, m in PROFILE.items() if j > 1)

    def difference_log(t):
        return sum(n*(2*(h*d*t/(2*CELLS)).sinh()).log() for d, n in diffs.items())

    ordinates = [gram(((0, total),))]
    for t in KNOTS[1:]:
        ordinates.append(gram(tuple((a*t, m) for a, m in primes))-difference_log(t))
    ctx.prec = 156
    for seg, (a, b) in enumerate(zip(KNOTS, KNOTS[1:])):
        for i in range(a, b):
            chord = (ordinates[seg]*(b-i)+ordinates[seg+1]*(i-a))/(b-a)
            yield 2*DIMENSION*slope_sum*h*i/CELLS+2*one_node-chord-difference_log(i+1)


@cache
def local_prime_term(p):
    logp = arb(p).log()
    total = arb(0)
    for m in range(1, 9):
        z = (arb(7)/25).sqrt()*m*logp
        f = (3*(z.sin()-z*z.cos())/z**3)**2
        total += f/(1+p**m)
    return 4*logp*total/28


def check_endpoints():
    primes = [p for p in range(2, 140) if all(p % r for r in range(2, isqrt(p)+1))]
    for sign in (-1, 1):
        accepted = []
        for index in (1, 2, 3):
            for a in range(1, 140):
                for b in range(1, 140//(index**4*a)+1):
                    if (sign*a-b) % 4 or (sign == 1 and a > b):
                        continue
                    cost = arb(index**4*a*b).log()
                    for p in primes:
                        # If p divides the index, an endpoint with valuation one still
                        # supplies an ideal factor of residue degree one.
                        count = sum(v % p == 0 and (index % p or v % (p*p))
                                    != 0 for v in (a, b))
                        if p == 2:
                            count = min(count, 1)
                        cost += DEGREE*count*local_prime_term(p)
                    if cost > arb(140).log():
                        continue
                    assert cost < arb(140).log()
                    assert (a == b == 1 and sign == 1) or (
                        index == 1 and min(a, b) == 1 and max(a, b) in primes
                    )
                    accepted.append((index, a, b))
        print(f"Endpoint sign {sign:+d}, number of signed and indexed cases: {len(accepted)}")


def main():
    ctx.prec = 3200
    h = (arb(2127)/2000).log()
    y = [arb(2*l+1-DIMENSION)/DIMENSION for l in range(DIMENSION)]
    logs = [-5*t**2-9*t**8-21*t**32 for t in y]
    avg = sum(logs)/DIMENSION
    weights = [(t-avg).exp() for t in logs]
    gram = weighted_grams(weights, h)
    scale = 2*DIMENSION*POWER_SUM
    v = sum(m*m for m in PROFILE.values())
    correction = DEGREE*sum(grid_log_volume(DIMENSION, m)-gram(((0, m),))
                            for m in PROFILE.values())/scale
    grid = {j: list(slope_cells(gram, max(weights).log(), j, m, h))
            for j, m in PROFILE.items()}
    common = [sum(row) for row in zip(*grid.values())]
    grouped = list(real_prime_savings(gram, h))
    real = [max(a, b+g) for a, b, g in zip(common, grid[1], grouped)]
    bases = [height(majorants(PROFILE), DEGREE, log_discriminant(c))+correction
             for c in range(DEGREE//4+1)]
    residual = []
    for k in range(1, DEGREE//2+1):
        b = arb(46)/100 if k == 1 else arb(42)/1000 if k <= 4 else arb(0)
        common_min = min((val/scale-b*h*(i+1)/CELLS).lower() for i, val in enumerate(common))
        real_min = min((val/scale-b*h*(i+1)/CELLS).lower() for i, val in enumerate(real))
        for c in range(k//2+1):
            s = k-2*c
            bound = bases[c]+b*h+s*real_min+2*c*common_min
            if (k, c) in [(1, 0), (2, 1)]:
                assert bound+v*arb(140).log()/scale > h
                degree_gain = 6*arb.pi()/(5*28*(arb(7)/25).sqrt())
                assert bound+DEGREE*v*degree_gain/scale > h
                residual.append(bound.exp())
            else:
                assert bound > h, (k, c, bound)
    print(f"Only (k,c)=(1,0),(2,1) remain. Trial quotients: {residual}.")
    check_endpoints()


if __name__ == "__main__":
    main()
