# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Exhaust the linear and quadratic coefficient boxes at five real places."""

from itertools import combinations_with_replacement, product

from flint import arb, arb_poly, ctx, fmpz, fmpz_poly


def coefficient_vectors(roots, lagrange, box):
    """Return a certified superset of the field integers in an embedding box."""
    centers = [(l+h)/arb(2) for l, h in box]
    radii = [(h-l)/arb(2) for l, h in box]
    grids = []
    for j in range(5):
        midpoint = sum(row[j]*c for row, c in zip(lagrange, centers))
        radius = sum(abs(row[j])*w for row, w in zip(lagrange, radii))
        lower = int((midpoint-radius).lower().floor().unique_fmpz())
        upper = int((midpoint+radius).upper().ceil().unique_fmpz())
        grids.append(range(lower, upper+1))
    result = {}
    for tail in product(*grids[1:]):
        f = arb_poly([0, *tail])
        marked = f(roots[-1])
        lo, hi = box[-1]
        # The other four coefficients restrict the remaining integer coefficient
        # to a translate of the short interval at the distinguished embedding.
        lower = max(grids[0].start, int((lo-marked).lower().ceil().unique_fmpz()))
        upper = min(grids[0].stop-1, int((hi-marked).upper().floor().unique_fmpz()))
        for c in range(lower, upper+1):
            values = [c+f(r) for r in roots]
            if all(not (v < l or v > h) for v, (l, h) in zip(values, box)):
                result[(c, *tail)] = values
    return result


def main():
    ctx.prec = 128
    p = fmpz_poly([3, 4, -5, -5, 1, 1])
    assert p.factor() == (1, [(p, 1)])
    assert p.resultant(p.derivative()) == 36497 and fmpz(36497).is_prime()
    root_balls = p.complex_roots()
    assert len(root_balls) == 5 and all(r.imag == 0 and m == 1 for r, m in root_balls)
    roots = sorted((r.real for r, _ in root_balls), key=float)
    assert all(l < h for l, h in zip(roots, roots[1:]))
    assert -2 < roots[0] and roots[3] < 2 < roots[4]
    w = arb(1)/8
    assert 0 < roots[4]**2-4 < w
    derivative = arb_poly(p.derivative())
    lagrange = []
    for r in roots:
        quotient = [arb(1)]
        for j in range(4, 0, -1):
            quotient.append(r*quotient[-1]+p[j])
        lagrange.append([v/derivative(r) for v in reversed(quotient)])

    intervals = [(-4, 0)]*4 + [(0, w)]
    linear = coefficient_vectors(roots, lagrange, intervals)
    zero = (0, 0, 0, 0, 0)
    expected = (zero, (-2, 1, 0, 0, 0), (-4, 0, 1, 0, 0))
    assert set(linear) == set(expected)
    traces = coefficient_vectors(roots, lagrange, [(-8, 0)]*4+[(0, 2*w)])
    norms = coefficient_vectors(roots, lagrange, [(0, 16)]*4+[(0, w*w)])
    assert (len(traces), len(norms)) == (9, 7)
    survivors = set()
    for a, values_a in traces.items():
        for b, values_b in norms.items():
            for (l, h), av, bv in zip(intervals, values_a, values_b):
                if av*av < 4*bv or l*l-l*av+bv < 0 or h*h-h*av+bv < 0:
                    break
            else:
                survivors.add((a, b))
    products = set()
    for v, z in combinations_with_replacement(expected, 2):
        b = (fmpz_poly(list(v))*fmpz_poly(list(z))) % p
        products.add((tuple(x+y for x, y in zip(v, z)), tuple(int(b[i]) for i in range(5))))
    assert survivors == products and len(products) == 6
    print("Three linear roots. Nine trace and seven norm candidates give six split quadratics.")


if __name__ == "__main__":
    main()
