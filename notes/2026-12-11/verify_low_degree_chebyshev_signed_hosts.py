"""Certificate for the small-degree Chebyshev trace census, using integers only.

Coefficients of a polynomial are listed in ascending order except in the
explicitly named Newton prefix functions. For a monic irreducible unit polynomial
of Mahler measure at most 7/4, test C_2(y)=y^2-2 and C_3(y)=y^3-3y in degrees at most four,
and |Im(y)| <=9/20 at every conjugate in degrees at most six. For m>=4 the
last test is necessary if C_m(y) is a root of a nonzero signed polynomial.

Every nonzero root of a signed word is an algebraic unit of modulus strictly
between 1/2 and 2, by trimming and comparing the largest term in both readings.
M cannot equal the nonintegral rational 7/4: its square is a product of
algebraic integers. No numerical root finder or external package is used.
"""

from itertools import product
from math import comb, gcd
from functools import reduce

NUM, DEN = 7, 4


def trace_bound(degree, power):
    # Sum |alpha_i|^j <= d-1 + M^j: for real a,b>=1, a+b<=1+ab.
    return degree - 1 + NUM**power // DEN**power


def prefixes(degree, count):
    """Enumerate leading coefficient and trace prefixes using Newton identities."""
    def extend(coefficients, traces):
        if len(traces) == count:
            yield coefficients, traces
            return
        j = len(traces) + 1
        offset = sum(a * z for a, z in zip(coefficients, reversed(traces)))
        bound = trace_bound(degree, j)
        for trace in range(-bound, bound + 1):
            if (offset + trace) % j == 0:
                coefficient = -(offset + trace) // j
                yield from extend(coefficients + (coefficient,), traces + (trace,))

    yield from extend((), ())


def continue_traces(descending, prefix, bounds):
    """Test the prescribed prefix and extend through all supplied powers."""
    d = len(descending) - 1
    if any(abs(t) > bounds[j] for j, t in enumerate(prefix, 1)):
        return False
    traces = list(prefix)
    for j in range(len(prefix) + 1, len(bounds)):
        trace = -sum(descending[i] * traces[-i] for i in range(1, min(j, d + 1)))
        if j <= d:
            trace -= j * descending[j]
        if abs(trace) > bounds[j]:
            return False
        traces.append(trace)
    return True


def squared_root_polynomial(poly):
    """Monic polynomial on the squared roots, including their multiplicities."""
    d = len(poly) - 1
    return tuple(
        sum((-1)**(i + d) * poly[i] * poly[2*j - i]
            for i in range(max(0, 2*j - d), min(d, 2*j) + 1))
        for j in range(d + 1)
    )


def below_measure_bound(poly):
    """Enclose M(P)^m between coefficient/binomial bounds and the L2 norm."""
    d = len(poly) - 1
    binomials = [comb(d, j) for j in range(d + 1)]
    numerator, denominator = NUM, DEN
    for _ in range(18):
        if any(abs(a) * denominator >= numerator * b
               for a, b in zip(poly, binomials)):
            return False
        if sum(a*a for a in poly) * denominator**2 < numerator**2:
            return True
        poly = squared_root_polynomial(poly)
        numerator *= numerator
        denominator *= denominator
    raise RuntimeError("Unresolved Mahler bound")


def divides(poly, divisor):
    current = list(poly)
    for shift in range(len(poly) - len(divisor), -1, -1):
        quotient = current.pop()
        for i, coefficient in enumerate(divisor[:-1]):
            current[shift + i] -= quotient * coefficient
    return not any(current)


def candidates(d):
    """Join top Newton prefixes to bottom prefixes read at the reciprocal unit."""
    left = list(prefixes(d, (d-1)//2))
    right = list(prefixes(d, d//2))
    bounds = [trace_bound(d, j) for j in range(13)]
    for constant in (-1, 1):
        for (top, top_traces), (bottom, bottom_traces) in product(left, right):
            # The first missing top coefficient comes from the bottom prefix.
            j = len(top) + 1
            if bottom:
                offset = sum(a*t for a, t in zip(top, reversed(top_traces)))
                if abs(offset + j*constant*bottom[-1]) > bounds[j]:
                    continue
            ascending = (constant,) + tuple(constant*a for a in bottom) + top[::-1] + (1,)
            if not continue_traces(ascending[::-1], top_traces, bounds):
                continue
            reciprocal = tuple(constant*a for a in ascending)
            if continue_traces(reciprocal, bottom_traces, bounds):
                yield ascending


def chebyshev_image(poly, m):
    """Newton identities for the polynomial on C_m(y), m=2,3."""
    d = len(poly) - 1
    traces = [d]
    for j in range(1, m*d + 1):
        value = -sum(poly[-1-i] * traces[j-i] for i in range(1, min(j, d+1)))
        if j <= d:
            value -= j * poly[-1-j]
        traces.append(value)
    image_traces = []
    for j in range(1, d+1):
        if m == 2:
            image_traces.append(sum(comb(j, i) * (-2)**(j-i) * traces[2*i]
                                    for i in range(j+1)))
        elif m == 3:
            image_traces.append(sum(comb(j, i) * (-3)**(j-i) * traces[j+2*i]
                                    for i in range(j+1)))
        else:
            raise ValueError(m)
    descending = [1]
    for j in range(1, d+1):
        value = -sum(a*t for a,t in zip(descending, reversed(image_traces[:j])))
        if value % j:
            raise ArithmeticError("Nonintegral Newton coefficient")
        descending.append(value // j)
    return tuple(reversed(descending))


def inside_unit_disk(poly):
    """Exact real Schur recursion, with equality excluded at the boundary."""
    while len(poly) > 1:
        low, high = poly[0], poly[-1]
        if abs(low) >= abs(high):
            return False
        # (high*P(T) - low*T^d P(1/T))/T. On the unit circle the
        # two polynomials have the same modulus before the scalar factors.
        # A common circle root persists under the reduction.
        row = [high*poly[j] - low*poly[-1-j] for j in range(1, len(poly))]
        content = reduce(gcd, row)
        poly = tuple(a//content for a in row)
    return bool(poly[0])


def possible_signed_host(poly):
    if abs(poly[0]) != 1:
        return False
    return all(inside_unit_disk(tuple(a << j for j, a in enumerate(reading)))
               for reading in (poly, poly[::-1]))


def multiply_linear(poly, constant, leading):
    out = [0] * (len(poly) + 1)
    for i, coefficient in enumerate(poly):
        out[i] += constant * coefficient
        out[i+1] += leading * coefficient
    return out


def in_horizontal_strip(poly):
    """Test every conjugate |Im y|<=9/20 by Cayley transform and Schur."""
    d = len(poly) - 1
    squares = squared_root_polynomial(poly)
    # H(Z) = product(Z^2+y_i^2), with roots +/- i*y_i.
    h = [0] * (2*d + 1)
    for j, a in enumerate(squares):
        h[2*j] = (-1)**(d+j) * a
    # Put Z=(w+1)/(w-1) + 9/20 = (29w+11)/(20w-20).
    # |w|<1 corresponds to Re(Z)<9/20. Equality is impossible:
    # y - conjugate(y) cannot be +/-9i/10, a non-algebraic-integer.
    result = [h[-1]]
    denominator = [1]
    for a in reversed(h[:-1]):
        result = multiply_linear(result, 11, 29)
        denominator = multiply_linear(denominator, -20, 20)
        result = [p + a*q for p,q in zip(result, denominator)]
    if not result[-1]:
        return False  # A root at Z=1+9/20 would already lie outside the strip.
    return inside_unit_disk(tuple(result))


def reduced(poly, divisor):
    d = len(divisor) - 1
    current = list(poly) + [0] * max(0, d-len(poly))
    for shift in range(len(current)-d-1, -1, -1):
        top = current.pop()
        for i, c in enumerate(divisor[:-1]):
            current[shift+i] -= top*c
    return tuple(current)


def check_periods(linear, golden):
    """Verify C_m at every surviving input, using its exact period modulo P."""
    for p in linear | golden:
        prev = reduced([2], p)
        now = reduced([0, 1], p)
        initial = prev, now
        period = 6 if p in linear else 10
        for m in range(period):
            # Evaluate each potential signed host at the remainder C_m(T).
            hits = []
            for q in linear | golden:
                val = reduced([0], p)
                for a in q[::-1]:
                    coeff = [0] * (len(val) + len(prev) - 1)
                    for i, v in enumerate(val):
                        for j, w in enumerate(prev):
                            coeff[i+j] += v*w
                    coeff[0] += a
                    val = reduced(coeff, p)
                if not any(val):
                    hits.append(q)
            multiple = (m % (3 if p in linear else 5)) == 0
            if multiple:
                if prev not in (reduced([2], p), reduced([-2], p)) or hits:
                    raise ArithmeticError((p, m, prev, hits))
            elif not hits:
                raise ArithmeticError((p, m, prev, hits))
            times_t = reduced((0,) + now, p)
            prev, now = now, tuple(a-b for a, b in zip(times_t, prev))
        if (prev, now) != initial:
            raise ArithmeticError(("unproved period", p))


def main():
    known_irreducibles = []
    linear = {(-1, 1), (1, 1)}
    golden = {(-1, -1, 1), (-1, 1, 1)}
    for d in range(1, 7):
        possible_factors = [f for f in known_irreducibles if 2*(len(f)-1) <= d]
        survivors = [set(), set(), set()]
        count = 0
        for p in candidates(d):
            if any(divides(p, f) for f in possible_factors) or not below_measure_bound(p):
                continue
            # A proper irreducible factor of smallest degree would be a monic
            # unit of degree <=d/2 and measure <=M(P), already in the census.
            known_irreducibles.append(p)
            count += 1
            if d <= 4:
                for j, m in enumerate((2, 3)):
                    if possible_signed_host(chebyshev_image(p, m)):
                        survivors[j].add(p)
            if in_horizontal_strip(p):
                survivors[2].add(p)
        expected = [linear | golden, golden, linear | golden]
        for j in ((0, 1, 2) if d <= 4 else (2,)):
            target = {f for f in expected[j] if len(f)-1 == d}
            if survivors[j] != target:
                raise ArithmeticError((d, j, survivors[j], target))
        print(f"degree {d}: {count} small irreducibles,"
              + (f" C2={len(survivors[0])}, C3={len(survivors[1])}," if d <= 4 else "")
              + f" strip={len(survivors[2])}")
    check_periods(linear, golden)
    print("Verified periods: linear inputs pass exactly when 3 does not divide m;")
    print("golden inputs pass exactly when 5 does not divide m.")


if __name__ == "__main__":
    main()
