"""Certify a strict binary rounding margin over a rectangle of quadratic coefficients."""
from fractions import Fraction as F


# Each row gives the degrees of three taps. The row sign specifies a
# prescribed zero at +1 or -1. All coefficients are determined by the roots.
TAPS = {
    -1: [(1,2,3), (1,2,5), (1,2,7), (1,2,9), (1,2,11), (1,3,5),
         (1,3,8), (1,4,5), (1,5,7), (2,3,4), (2,3,7), (2,4,7),
         (3,4,5), (3,4,8)],
    1: [(1,2,4), (1,3,5), (1,4,8), (2,3,5), (2,4,5)],
}


def determinant(u, v, w):
    return (u[0] * (v[1]*w[2]-v[2]*w[1])
            - v[0] * (u[1]*w[2]-u[2]*w[1])
            + w[0] * (u[1]*v[2]-u[2]*v[1]))


def certified_margin(center, halfwidth, b, b_error, signs=(-1, 1)):
    # Remainders of 1,z,...,z^11 modulo 1-center*z+b*z^2.
    powers = [(F(1), F(0))]
    for _ in range(11):
        x,y = powers[-1]
        powers.append((-y/b, x+center*y/b))
    best = None
    for sign in signs:
        target = (1,0,1)
        for taps in TAPS[sign]:
            u,v,w = [(*powers[j], sign**j) for j in taps]
            det = determinant(u,v,w)
            if not det:
                continue
            coeff = [determinant(target,v,w)/det, determinant(u,target,w)/det,
                     determinant(u,v,target)/det]
            q = [F(1)] + [F(0)]*max(taps)
            for j,c in zip(taps,coeff):
                q[j] = -c
            quotient = []
            for i in range(len(q)):
                previous = quotient[i-1] if i else 0
                earlier = quotient[i-2] if i >= 2 else 0
                quotient.append(q[i] + center*previous - b*earlier)
            assert quotient[-2:] == [0,0]
            assert sum(value*sign**j for j,value in enumerate(quotient)) == 0
            upper = sum(abs(x) for x in coeff) + (halfwidth+b_error)*sum(map(abs,quotient))
            if best is None or upper < best:
                best = upper
    return best


def main():
    b = F(2353,2000)
    b_error = F(1,2000)
    right = F(217,100)
    assert 4*(b+b_error) < right**2 and 1-right+b-b_error > 0
    count = 128
    halfwidth = right/(2*count)
    largest = max(certified_margin((2*j+1)*halfwidth, halfwidth, b, b_error)
                  for j in range(count))
    assert largest < F(39,20), float(largest)
    print("All 128 coefficient intervals admit a filter with tail norm below 39/20.")
    outer_b = F(1177, 1000)
    outer_bound = max(
        certified_margin((2*j+1)*halfwidth, halfwidth, outer_b, F(0), signs=(-1,))
        for j in range(count)
    )
    assert outer_bound < F(19, 10), float(outer_bound)
    print("At b=1.177 all 128 intervals admit a zero at -1 with tail norm below 19/10.")


if __name__ == "__main__":
    main()
