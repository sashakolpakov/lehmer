"""Verify collision and reversal rates for T^3 - T - 1. Requires python-flint."""
from collections import Counter, deque
from fractions import Fraction

from flint import acb, acb_poly, arb, ctx, fmpq, fmpz_poly


def returning_graph(polynomial):
    coefficients = tuple(map(int, polynomial.coeffs()[:-1]))
    degree = len(coefficients)
    roots = acb_poly(polynomial).roots(tol=1e-24)
    assert len(roots) == degree
    assert all(abs(z) < 1 or abs(z) > 1 for z in roots)
    # A prefix leading back to zero satisfies the geometric tail bound at
    # every expanding root. Complex conjugate roots give the same test.
    tests = [
        ([z**i for i in range(degree)], 1 / (abs(z) - 1))
        for z in roots if abs(z) > 1 and not z.imag < 0
    ]

    def can_return(state):
        for powers, limit in tests:
            value = sum((a * b for a, b in zip(state, powers) if a), acb(0))
            if abs(value) > limit:  # A true ball comparison certifies exclusion.
                return False
        return True

    zero = (0,) * degree
    indices = {zero: 0}
    pending = deque([zero])
    rejected = set()
    edges = []
    while pending:
        state = pending.popleft()
        shifted = [a - state[-1] * b for a, b in zip((0,) + state[:-1], coefficients)]
        row = []
        for digit, weight in ((-1, 1), (0, 2), (1, 1)):
            successor = (shifted[0] + digit, *shifted[1:])
            if successor not in indices:
                if successor in rejected:
                    continue
                if not can_return(successor):
                    rejected.add(successor)
                    continue
                indices[successor] = len(indices)
                pending.append(successor)
            row.append((indices[successor], weight))
        edges.append(row)

    predecessors = [[] for _ in edges]
    for i, row in enumerate(edges):
        for j, _ in row:
            predecessors[j].append(i)
    live = {0}
    pending = deque([0])
    while pending:
        for previous in predecessors[pending.popleft()]:
            if previous not in live:
                live.add(previous)
                pending.append(previous)
    live_indices = {i: j for j, i in enumerate(sorted(live))}
    return [
        [(live_indices[j], weight) for j, weight in edges[i] if j in live]
        for i in sorted(live)
    ]


def apply(rows, vector):
    return [sum(weight * vector[j] for j, weight in row) for row in rows]


def spectral_bracket(rows, low, high):
    low, high = Fraction(low), Fraction(high)
    previous = [1] * len(rows)
    for _ in range(223):
        previous = apply(rows, previous)
    current = apply(rows, previous)
    assert all(low * a < b < high * a for a, b in zip(previous, current))
    return (arb(fmpq(low.numerator, low.denominator)),
            arb(fmpq(high.numerator, high.denominator)))


def direct_modular_counts(prime, x, width):
    # Independent check by evaluating every binary word at both field elements.
    first, second = 1, 1
    inverse = pow(x, -1, prime)
    endpoints = [(0, 0)]
    for _ in range(width):
        endpoints += [((a + first) % prime, (b + second) % prime) for a, b in endpoints]
        first = first * x % prime
        second = second * inverse % prime
    return tuple(sum(c*c for c in counts.values()) for counts in
                 (Counter(a for a, _ in endpoints), Counter(endpoints)))


def theta_sum(argument):
    cutoff = 12
    partial = 1 + 2 * sum((-argument * j*j).exp() for j in range(1, cutoff))
    tail = 2 * (-argument * cutoff**2).exp() / (1 - (-argument * (2*cutoff + 1)).exp())
    return partial, partial + tail


def check_universal_exponents():
    theta_lower = arb('1.3247179572447')
    assert theta_lower > 1 and theta_lower**3 - theta_lower - 1 < 0
    s = arb(15) / 16
    _, theta_upper = theta_sum(s * theta_lower**4)
    bracket = (s / arb.pi()).sqrt() * ((1/s - 1)**2 * 3/2).exp() * theta_upper
    assert -bracket.log() / arb(2).log() > arb('0.71018')
    cutoff = arb('1.32497')
    assert 4*cutoff**8 - 5*cutoff**6 - 2*cutoff**4 - 5*cutoff**2 + 4 < 0
    numerator, _ = theta_sum(arb(1)/2)
    _, denominator = theta_sum(cutoff**4 / 2)
    assert (numerator / denominator).log() / (2 * arb(2).log()) > arb('0.40357')


def main():
    ctx.prec = 96
    check_universal_exponents()
    polynomial = fmpz_poly([-1, -1, 0, 1])
    reciprocal = fmpz_poly([-1, 0, 1, 1])
    scalar = returning_graph(polynomial)
    joint = returning_graph(polynomial * reciprocal)
    assert (len(scalar), len(joint)) == (179, 8415)
    scalar_low, scalar_high = spectral_bracket(scalar, '3.01951905264', '3.01951905266')
    joint_low, joint_high = spectral_bracket(joint, '2.27983790959', '2.27983790962')
    counts = []
    for rows in (scalar, joint):
        vector = [1] + [0] * (len(rows) - 1)
        for _ in range(13):
            vector = apply(rows, vector)
        counts.append(vector[0])
    assert tuple(counts) == direct_modular_counts(9239, 21, 13)
    log2 = arb(2).log()
    assert (scalar_low / joint_high).log() / log2 > arb('0.40538751')
    assert (scalar_high / joint_low).log() / log2 < arb('0.40538753')
    assert (4 * joint_low / scalar_high**2).log() / log2 > arb('0.00029370')
    assert (4 * joint_high / scalar_low**2).log() / log2 < arb('0.00029371')
    print(f'Graph sizes: {len(scalar)}, {len(joint)}. Width-13 counts: {counts}.')
    print('Certified reversal exponent (0.40538751, 0.40538753).')
    print('Certified joint-to-independent exponent (0.00029370, 0.00029371).')


if __name__ == '__main__':
    main()
