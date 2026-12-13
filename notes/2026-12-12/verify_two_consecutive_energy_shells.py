"""Exactly count two low spectral shells on a 1,037-bit prime cycle."""
from math import isqrt

from flint import arb, ctx, fmpz


def reduced_basis(p, x, gram):
    def dot(v, w):
        a, b, c = gram
        return v[0]*(a*w[0] + b*w[1]) + v[1]*(b*w[0] + c*w[1])
    v, w = (1, x), (0, p)
    while True:
        if dot(w, w) < dot(v, v):
            v, w = w, v
        q1 = dot(v, v)
        mixed = dot(v, w)
        if 2*abs(mixed) <= q1:
            break
        k = (2*mixed + q1)//(2*q1)
        w = (w[0]-k*v[0], w[1]-k*v[1])
    assert abs(v[0]*w[1] - v[1]*w[0]) == p
    q1, mixed, q2 = dot(v, v), dot(v, w), dot(w, w)
    assert 2*abs(mixed) <= q1 <= q2
    return q1, mixed, q2


def main():
    ctx.prec = 160
    p = (4953 << 1024) + 1
    x = int((1 + fmpz(5).sqrtmod(fmpz(p)))*((p+1)//2) % p)
    assert (x*x-x-1) % p == 0
    # Proth's elementary proof: each prime divisor q of p has v_2(q-1)
    # at least 1024 from this congruence, so q > sqrt(p).
    assert pow(x, (p-1)//2, p) == p-1
    assert (1 << 1024)**2 > p
    n = p.bit_length()-1
    assert n == 1036
    a, b = 1, 0
    g00 = g01 = g11 = 0
    for _ in range(n):
        g00, g01, g11 = g00+a*a, g01+a*b, g11+b*b
        a, b = b, a+b
    q1, mixed, q2 = reduced_basis(p, x, (g00, g01, g11))
    # t^2=10001 q1/(4p^2). For all three tested radii the trace
    # recurrence is exact by the sine bound and |v_i| < 1/3.
    num = 10001*q1
    assert 16*num * 10**30 < 4*p*p
    # At r<=4t, ||v||^2 <= (1+10^-25)Y/pi^2 when Y<=pi^2 r^2;
    # this follows from arcsin(u)/u <= (1-u^2)^(-1/2).
    precision = 10**25
    limit = isqrt(2*16*10001//4 + 1) + 3
    counts = [0, 0, 0]
    for i in range(-limit, limit+1):
        for j in range(-limit, limit+1):
            value = 4*(i*i*q1 + 2*i*j*mixed + j*j*q2)
            assert value >= 2*q1*(i*i+j*j)
            for k, scale in enumerate((1, 4, 16)):
                bound = scale*num
                if value <= bound:
                    counts[k] += 1
                else:
                    assert precision*value > (precision+1)*bound
    assert 2*q1*(limit+1)**2*precision > 16*num*(precision+1)
    assert counts == [7121, 28479, 113993]
    near, middle, outer = counts
    band1, band2 = middle-near, outer-middle
    degree = (arb(band2)/band1).log()/arb(2).log()
    t2 = arb(num)/(4*arb(p)**2)
    Hobs = (arb(p)*arb.pi()*3*t2/band1).log()/n
    H = ((1+arb(5).sqrt())/2).log()
    assert arb('2.00138407453') < degree < arb('2.00138407454')
    assert arb('0.48043575717') < Hobs < arb('0.48043575718')
    print(f'Prime bit length {p.bit_length()}, graph width {n}.')
    print(f'Cumulative counts {counts}; consecutive shell counts {band1}, {band2}.')
    print(f'Observed degree {degree}; inferred measure per site {Hobs}; true {H}.')
    return counts, degree, Hobs


if __name__ == '__main__':
    main()
