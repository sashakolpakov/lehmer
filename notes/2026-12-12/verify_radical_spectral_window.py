"""Verify the two plastic seed blocks and the four-site uniform saddle."""
from collections import Counter
from fractions import Fraction
from math import factorial
from flint import arb, ctx


def binary_lane(m):
    generators = []
    g = (1, 0, 0)
    counts = Counter({(0, 0, 0): 1})
    for _ in range(m):
        generators.append(g)
        counts.update({tuple(i + j for i, j in zip(y, g)): w for y, w in list(counts.items())})
        a, b, c = g
        g = c, a + c, b

    def overlap(t):
        return sum(w * counts[tuple(i + j for i, j in zip(y, t))] for y, w in counts.items())

    c0 = overlap((0, 0, 0))
    one = sum(overlap(t) for t in generators)
    both = sum(overlap(tuple(a + sign*b for a, b in zip(g, h)))
               for g in generators for h in generators for sign in (-1, 1))
    mean = Fraction(m*c0 - one, 2*c0)
    second = Fraction(2*m*m*c0 - 4*m*one + both, 8*c0)
    return Fraction(c0, 4**m), mean, second - mean**2


def uniform_saddle(s):
    x = s / 2
    assert 0 < x < 1
    values = [x.bessel_i(j) for j in range(24)]
    total = values[0]**3 + 2*sum(i**3 for i in values[1:22])
    derivative = 3*values[0]**2*values[1]
    derivative += 3*sum(values[j]**2*(values[j-1] + values[j+1]) for j in range(1, 22))
    # For x<1, I_j(x) <= exp(1/4) 2^(-j)/j!. All omitted terms
    # in total or derivative are bounded by the first envelope times 2.
    b21 = arb('0.25').exp() / (2**21 * factorial(21))
    tail = 20*b21**3
    total += arb(0, tail)
    derivative += arb(0, tail)
    cost = s/2 - (values[0]*total).log()/4
    slope = arb(1)/2 - (values[1]/values[0] + derivative/total)/8
    return cost, slope


def main():
    ctx.prec = 160
    finite = [binary_lane(j) for j in (4, 5)]
    assert finite == [
        (Fraction(5, 64), Fraction(17, 20), Fraction(53, 200)),
        (Fraction(13, 256), Fraction(97, 104), Fraction(3643, 10816))]
    sl = arb('1.821879859597357567033153413')
    sr = arb('1.821879859597357567033153415')
    cl, ml = uniform_saddle(sl)
    cr, mr = uniform_saddle(sr)
    assert ml > arb(1)/4 > mr
    log2 = arb(2).log()
    assert cr < log2
    exponent_lo = 1-(cr-sl/4)/log2
    exponent_hi = 1-(cl-sr/4)/log2
    assert arb('0.67628465291928756696902534') < exponent_lo
    assert exponent_hi < arb('0.67628465291928756696902536')
    raw = 1-((arb(64)/5).log()/4 + (arb(63)/80).log())/log2
    assert arb('0.42513019510928') < raw < arb('0.42513019510930')
    print(f'Finite blocks (mass, mean, variance): {finite}.')
    print(f'Uniform tilt: ({sl}, {sr}); cost: ({cl}, {cr}).')
    print(f'Raw unit-window exponent: ({exponent_lo}, {exponent_hi}).')


if __name__ == '__main__':
    main()
