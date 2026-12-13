"""Rational certificates for signed binary words at Chebyshev traces."""
from fractions import Fraction as F
from math import factorial


def strip_rectangle(lo, hi, left, right, depth=0):
    # For r=|y|², c=cos(arg(y²)) is at least 1-2(9/20)²/r.
    # Parameterize that entire range by t in [0,1].
    def cosine(r, t):
        return 1 - F(81, 200)/r * (1-t)

    cmin, cmax = cosine(lo, left), cosine(hi, right)
    amin, amax = sorted((lo+1/lo, hi+1/hi))
    radius = max(lo, 1/hi)
    first = amax - 2*cmin
    second = amax**2 - 3 + 4*max(cmin**2, cmax**2) - 2*min(amin*cmin, amax*cmin)
    if first * second < F(21, 50)**2 * radius**5:
        return 1
    assert depth < 40
    if depth % 2 == 0:
        mid = (lo+hi)/2
        return (strip_rectangle(lo, mid, left, right, depth+1)
                + strip_rectangle(mid, hi, left, right, depth+1))
    mid = (left+right)/2
    return (strip_rectangle(lo, hi, left, mid, depth+1)
            + strip_rectangle(lo, hi, mid, right, depth+1))


def thin_strip(lo, hi, depth=0):
    # |v(v²-1)(v²-2)|², with s=(Re v)² in [lo,hi] and (Im v)²<=w.
    w = F(9, 400)
    upper = hi + w
    for a in (1, 2):
        upper *= max((lo-a)**2, (hi-a)**2) + 2*(hi+a)*w + w*w
    if upper < 1:
        return 1
    assert depth < 32
    mid = (lo+hi)/2
    return thin_strip(lo, mid, depth+1) + thin_strip(mid, hi, depth+1)


def check_finite_core_constants():
    degree = 3_000_000
    measure = F(38, 25)
    e_lower, e_upper = F(19, 7), F(68, 25)
    assert sum(F(1, factorial(j)) for j in range(6)) > e_lower
    assert sum(F(1, factorial(j)) for j in range(6)) + F(7, 6*factorial(6)) < e_upper
    assert e_lower**15 > degree and e_lower**98 > 2 * 5**60 and e_lower > measure**2
    energy = F(120, degree)
    assert 2*energy < (F(1, 100) - F(2, degree))**2
    assert F(1, 100) < F(2, 3*59)
    assert energy/8 < (F(1, 440) - F(1, degree))**2
    assert F(1, 440) < F(7, 50*59)
    arcsine_argument = F(7, 40)  # pi/18 < (22/7)/18 < 7/40
    assert F(22, 7*18) < arcsine_argument
    assert 2*arcsine_argument/(1-arcsine_argument**2/6) < F(9, 25)

    log_measure = F(9, 50)**3 / 4
    assert e_upper**27 < 15**10
    assert 1/(1-2*log_measure) < F(251, 250)
    assert e_upper/(1-F(1, 250)) < F(11, 4)
    assert e_upper**4/(1-F(4, 250)) < 57
    q = 1/e_lower
    assert 1 + 2*(q + q**4/(1-q**5)) < F(9, 5)
    derivative = 4*(F(4, 11) + F(4, 57))/F(9, 5)
    assert log_measure*derivative > F(7, 5000)
    assert sum(F(7, 10)**j/factorial(j) for j in range(5)) > 2


def main():
    bound = F(7, 4)
    boxes = sum(strip_rectangle(lo, hi, F(0), F(1))
                for lo, hi in [(1/bound**2, F(1)), (F(1), bound**2)])
    assert F(21, 50)**7 * bound**10 < 1
    assert (F(3, 8)**5) * bound**8 < 1
    assert 2**5 > bound**5
    intervals = thin_strip(F(0), F(9, 4))
    # 8 sinh(asinh(1)/4)<9/5 follows by putting sinh(t)=9/40 in
    # sinh(4t)=4 sinh(t) cosh(t)(1+2 sinh(t)^2) and squaring.
    v = F(9, 40)
    assert 16*v**2*(1+v**2)*(1+2*v**2)**2 > 1
    # The theta quotient at measure 7/4 exceeds phi.
    e_hi = sum(F(1, factorial(j)) for j in range(9)) + F(10, 9*factorial(9))
    numerator = 1 + 2*(1/e_hi + 1/e_hi**4)
    arg = bound**2
    q = 1/sum(arg**j/F(factorial(j)) for j in range(16))
    denominator = 1 + 2*(q + q**4/(1-q**5))
    ratio = numerator/denominator
    assert ratio > 1 and ratio**2-ratio-1 > 0
    check_finite_core_constants()
    print(f'Small-degree strip: {boxes} rational rectangles.')
    print(f'Separated traces: {intervals} intervals, each with squared modulus below one.')
    print('Degree cutoffs and the strict golden-ratio comparison passed.')
    print('The finite-core degree bound and the 1/500 collision exponent passed.')


if __name__ == '__main__':
    main()
