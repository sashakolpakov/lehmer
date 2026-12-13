"""Exact checks on sixth-root lanes and short relations at powers of a Salem unit."""

from fractions import Fraction
from math import gcd, isqrt, prod


# Polynomials are in ascending order. The trace cubic is z^3-4z-1.
POLYNOMIAL = (1, 0, -1, -1, -1, 0, 1)
RADICAL_DEGREE = 6
PRIME = 4_722_366_201_325_932_249_089
GAMMA = 4


def evaluate(coefficients, value):
    result = 0
    for coefficient in reversed(coefficients):
        result = result * value + coefficient
    return result


def check_fields():
    # The trace cubic has no rational root and changes sign across each of
    # (-2,-1), (-1,0), (2,3). At an interior root z^2-4 is negative, so it
    # is not a square in the totally real cubic field. The lift has degree 6.
    trace = lambda z: z**3 - 4*z - 1
    assert trace(-1) and trace(1)
    assert all(trace(a) * trace(b) < 0 for a, b in ((-2, -1), (-1, 0), (2, 3)))
    assert (-4 * (-4)**3 - 27)**2 * trace(2) * trace(-2) == 229**2

    # 37 does not divide the power-basis discriminant, so this simple root
    # gives a degree-one prime of the full integer ring. The image of beta
    # has order 36. If e=[K(beta^(1/6)):K], the norm of the radical is a
    # unit whose sixth power is beta^e. Reduction here forces 6|e, hence e=6.
    assert 229 % 37 and evaluate(POLYNOMIAL, 2) % 37 == 0
    assert pow(2, 36, 37) == 1 and all(pow(2, 36 // q, 37) != 1 for q in (2, 3))

    # Complete Lucas certificate for PRIME. The order of 3 is PRIME-1.
    factors = {2: 24, 17: 1, 241: 1, 1559: 1, 2909: 1, 15149: 1}
    assert prod(q**e for q, e in factors.items()) == PRIME - 1
    assert all(all(q % d for d in range(2, isqrt(q) + 1)) for q in factors)
    assert pow(3, PRIME - 1, PRIME) == 1
    assert all(gcd(pow(3, (PRIME - 1) // q, PRIME) - 1, PRIME) == 1 for q in factors)
    beta_mod = pow(GAMMA, RADICAL_DEGREE, PRIME)
    assert beta_mod == 4096 and evaluate(POLYNOMIAL, beta_mod) == PRIME


def times_beta(vector):
    # beta^6 = -1 + beta^2 + beta^3 + beta^4.
    a, b, c, d, e, f = vector
    return -f, a, b + f, c + f, d + f, e


def lane_size(positions):
    vector = (1, 0, 0, 0, 0, 0)
    support = {(0,) * len(vector)}
    for i in range(1 + max(positions, default=-1)):
        if i in positions:
            support |= {tuple(a + b for a, b in zip(z, vector)) for z in support}
        vector = times_beta(vector)
    return len(support)


def check_mask(width, period, offsets, expected=None):
    sites = [i for i in range(width) if i % period in offsets]
    modular = {0}
    for i in sites:
        weight = pow(GAMMA, i, PRIME)
        modular |= {(s + weight) % PRIME for s in modular}

    # Over K, the basis 1,gamma,...,gamma^5 keeps all six lanes independent.
    # The modular support is a quotient; equal cardinalities certify that
    # every labeled distinction on this mask survives the reduction.
    lanes = [{i // RADICAL_DEGREE for i in sites if i % RADICAL_DEGREE == r}
             for r in range(RADICAL_DEGREE)]
    native = prod(lane_size(k) for k in lanes)
    assert len(modular) == native
    if expected is not None:
        assert native == expected
    return len(sites), native


def check_masks():
    # Width 39 keeps the two dense prime-stride tests directly enumerable.
    # Every offset contains a native collision in at least one lane.
    for stride, expected in ((2, (984064, 507904)), (3, (7936, 7936, 7936))):
        for offset, count in enumerate(expected):
            size, support = check_mask(39, stride, {offset}, count)
            assert support < 2**size
            print(f"width=39, stride={stride}, offset={offset}: {size} sites, support {support}")

    assert check_mask(39, 6, {0, 1, 5}) == (20, 984064)
    # Prime stride coprime to 6; cycles through all lanes, jumping by beta^5
    # on each return. All offsets here retain distinct binary words.
    for r in range(5):
        size, support = check_mask(39, 5, {r})
        assert support == 2**size
    # Full natural width, for the six sparse single-lane masks.
    width = PRIME.bit_length()
    assert width == 72
    for r in range(6):
        assert check_mask(width, 6, {r}) == (12, 2762)
    print("width=72, all six offsets modulo 6: 12 sites, support 2762 each")


def newton_trace_powers(limit):
    descending = POLYNOMIAL[::-1]
    degree = len(descending) - 1
    traces = [degree]
    for k in range(1, limit + 1):
        total = sum(descending[j] * traces[k - j] for j in range(1, min(k - 1, degree) + 1))
        traces.append(-total - (k * descending[k] if k <= degree else 0))
    return traces


def powered_polynomial(g, traces):
    descending = [1]
    for k in range(1, len(POLYNOMIAL)):
        total = sum(descending[k-j] * traces[g*j] for j in range(1, k + 1))
        coefficient, remainder = divmod(-total, k)
        assert not remainder
        descending.append(coefficient)
    return tuple(reversed(descending))


def has_multiple(poly, degree_limit, bound):
    # Monic with constant 1. Test degree exactly degree_limit; lower-degree
    # candidates can be padded by a monomial. Normalize the leading sign.
    extra = degree_limit - len(poly) + 1
    assert 0 <= extra <= 2 and poly[0] == poly[-1] == 1
    if extra == 0:
        return max(map(abs, poly)) <= bound
    for lead in range(1, bound + 1):
        for constant in range(-bound, bound + 1):
            if extra == 1:
                middle_values = (0,)
            else:
                # The coefficients next to both ends bound the middle entry
                # of the multiplier before any interior tests are applied.
                low = max(-bound - poly[1]*constant, -bound - poly[-2]*lead)
                high = min(bound - poly[1]*constant, bound - poly[-2]*lead)
                middle_values = range(low, high + 1)
            for middle in middle_values:
                multiplier = (constant, lead) if extra == 1 else (constant, middle, lead)
                values = [0] * (degree_limit + 1)
                for j, a in enumerate(multiplier):
                    for k, b in enumerate(poly):
                        values[j+k] += a*b
                if max(map(abs, values)) <= bound:
                    return True
    return False


def minimum_height(poly, degree_limit):
    low, high = 0, max(map(abs, poly))
    while high - low > 1:
        mid = (high + low) // 2
        if has_multiple(poly, degree_limit, mid):
            high = mid
        else:
            low = mid
    assert has_multiple(poly, degree_limit, high)
    assert not has_multiple(poly, degree_limit, high - 1)
    return high


def check_powered_polynomials():
    exponents = (1, 2, 3, 5, 8, 13, 20, 31, 64, 127)
    low = Fraction(1_401_268, 1_000_000)
    high = Fraction(1_401_269, 1_000_000)
    assert evaluate(POLYNOMIAL, low) < 0 < evaluate(POLYNOMIAL, high)
    traces = newton_trace_powers(6 * max(exponents))
    beta_mod = pow(GAMMA, RADICAL_DEGREE, PRIME)
    for g in exponents:
        poly = powered_polynomial(g, traces)
        assert poly == poly[::-1] and poly[0] == 1
        assert evaluate(poly, pow(beta_mod, g, PRIME)) % PRIME == 0
        # Independent integer check in the original native power basis.
        vector = (0,) * 6
        for coefficient in reversed(poly):
            for _ in range(g):
                vector = times_beta(vector)
            vector = (vector[0] + coefficient, *vector[1:])
        assert vector == (0,) * 6

        height = max(map(abs, poly))
        # For a degree-m multiple of height B and the positive root R=beta^g,
        # dividing its root equation by its leading power gives
        # 1 <= B sum_{j=1}^m R^-j. At any degree this also gives B > R-1.
        # In the other direction all elementary symmetric sums have size
        # <= binom(6,3) R, since only R lies outside the unit circle.
        assert low**g - 1 < height <= 20 * high**g
        if g <= 8:
            minima = []
            for m in (6, 7, 8):
                bound = minimum_height(poly, m)
                assert bound * sum(low**(-g*j) for j in range(1, m+1)) > 1
                minima.append(bound)
            print(f"g={g}: P_g={poly}, minimum heights through degrees 6,7,8: {minima}")
        else:
            print(f"g={g}: P_g height {height}; geometric height bounds passed")


if __name__ == '__main__':
    check_fields()
    check_masks()
    check_powered_polynomials()
