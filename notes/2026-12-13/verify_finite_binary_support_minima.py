"""Certify the minima of ordinary binary support over nontorsion units through width 30."""

from fractions import Fraction
from math import ceil, floor


GOLDEN = (-1, -1, 1)
PLASTIC = (-1, -1, 0, 1)
WIDTH = 30


def independent_set_bound(width, degree):
    """Count independent sublists from the largest allowed size of each flat."""
    count = Fraction(1)
    total = 1
    blocks, tail = divmod(width, degree)
    for rank in range(min(width, degree)):
        occupied = rank * blocks + min(rank, tail)
        if rank == 1:
            occupied = 1  # Distinct powers are never rationally proportional.
        count *= Fraction(width - occupied, rank + 1)
        total += ceil(count)
    return total


def support_sizes(polynomial, width, cap=None):
    """Count the remainders of binary polynomials by an injective integer encoding."""
    degree = len(polynomial) - 1
    power = (1,) + (0,) * (degree - 1)
    powers = []
    for _ in range(width):
        powers.append(power)
        shifted = (0,) + power[:-1]
        power = tuple(x - power[-1] * c for x, c in zip(shifted, polynomial))

    scales = [1]
    for j in range(degree - 1):
        coordinate_range = sum(abs(v[j]) for v in powers)
        scales.append(scales[-1] * (1 + coordinate_range))
    endpoints = {0}
    counts = []
    for v in powers:
        step = sum(value * place for value, place in zip(v, scales))
        endpoints.update({x + step for x in endpoints})
        counts.append(len(endpoints))
        if cap is not None and len(endpoints) > cap:
            break
    return counts


def newton_prefixes(degree):
    """List the possible leading coefficient blocks using Newton's identities."""
    prefixes = [((), ())]
    for j in range(1, degree // 2 + 1):
        bound = Fraction(degree * (4**j + 1), 2 ** (j + 1))
        extended = []
        for coefficients, traces in prefixes:
            known = sum(a * s for a, s in zip(coefficients, reversed(traces)))
            for c in range(ceil((-bound - known) / j), floor((bound - known) / j) + 1):
                extended.append((coefficients + (c,), traces + (-known - j * c,)))
        prefixes = extended
    return [coefficients for coefficients, _ in prefixes]


def traces_fit(polynomial):
    coefficients = polynomial[::-1]
    degree = len(coefficients) - 1
    traces = [degree]
    for j in range(1, 11):
        trace = -sum(coefficients[i] * traces[j - i] for i in range(1, min(j, degree + 1)))
        if j <= degree:
            trace -= j * coefficients[j]
        if abs(trace) * 2 ** (j + 1) > degree * (4**j + 1):
            return False
        traces.append(trace)
    return True


def divide_by_monic(dividend, divisor):
    remainder = list(dividend)
    quotient = [0] * max(0, len(dividend) - len(divisor) + 1)
    for i in reversed(range(len(quotient))):
        quotient[i] = remainder[i + len(divisor) - 1]
        for j, c in enumerate(divisor):
            remainder[i + j] -= quotient[i] * c
    return quotient, remainder[:len(divisor) - 1]


def small_cyclotomics(degree):
    polynomials = {}
    for k in range(1, 2 * degree**2 + 1):
        current = [-1] + [0] * (k - 1) + [1]
        for divisor, factor in polynomials.items():
            if k % divisor == 0:
                current, remainder = divide_by_monic(current, factor)
                assert not any(remainder)
        polynomials[k] = current
    return [f for f in polynomials.values() if len(f) <= degree + 1]


def reciprocal(polynomial):
    return tuple(polynomial[0] * c for c in reversed(polynomial))


def candidates(degree):
    prefixes = newton_prefixes(degree)
    cyclotomics = small_cyclotomics(degree)
    for unit in (-1, 1):
        for lower in prefixes:
            low = tuple(unit * c for c in lower)
            for upper in prefixes:
                high = upper[::-1]
                if degree % 2 == 0:
                    if low[-1] != high[0]:
                        continue
                    high = high[1:]
                polynomial = (unit,) + low + high + (1,)
                negative = tuple((-1) ** (degree + i) * c for i, c in enumerate(polynomial))
                inverse = reciprocal(polynomial)
                if polynomial != min(polynomial, negative, inverse, reciprocal(negative)):
                    continue
                if not traces_fit(polynomial) or not traces_fit(inverse):
                    continue
                if any(not any(divide_by_monic(polynomial, h)[1]) for h in cyclotomics):
                    continue
                yield polynomial


def modular_sizes(polynomial, width, bound):
    degree = len(polynomial) - 1
    base = 2
    while base**degree < 2 * bound:
        base += 1
    modulus = abs(sum(c * base**j for j, c in enumerate(polynomial)))
    assert modulus > 1
    mask = (1 << modulus) - 1
    seen, step = 1, 1
    counts = []
    for _ in range(width):
        seen |= ((seen << step) & mask) | (seen >> (modulus - step))
        counts.append(seen.bit_count())
        step = (step * base) % modulus
    return counts


def plastic_transition():
    """Build the digit transition for the lexicographic plastic-word automaton."""

    scale = 10**6
    lower, upper = 1_324_717, 1_324_718
    assert lower**3 - lower * scale**2 < scale**3 < upper**3 - upper * scale**2

    def could_be_close(a, b, c):
        # Keep every difference whose real value could lie in [-4,4].
        linear = (b * scale * lower, b * scale * upper)
        quadratic = (c * lower**2, c * upper**2)
        low = a * scale**2 + min(linear) + min(quadratic)
        high = a * scale**2 + max(linear) + max(quadratic)
        return low <= 4 * scale**2 and high >= -4 * scale**2

    def extend(states, bit):
        # Read most significant digit first. A smaller competitor can start here.
        reachable = {(1, 0, 0)} if bit else set()
        for a, b, c in states:
            for other_bit in (0, 1):
                value = (c + bit - other_bit, a + c, b)
                if value == (0, 0, 0):
                    return None
                if could_be_close(*value):
                    reachable.add(value)
        return frozenset(reachable)

    return extend


def plastic_lexicographic_counts(width):
    """Count binary words with no lexicographically smaller equal representation."""
    from collections import defaultdict

    extend = plastic_transition()
    counts = []
    populations = {frozenset(): 1}
    transitions = {}
    for _ in range(width):
        following = defaultdict(int)
        for states, count in populations.items():
            for bit in (0, 1):
                edge = (states, bit)
                if edge not in transitions:
                    transitions[edge] = extend(states, bit)
                successor = transitions[edge]
                if successor is not None:
                    following[successor] += count
        populations = following
        counts.append(sum(populations.values()))
    return counts


def main():
    counts = support_sizes(GOLDEN, 8) + support_sizes(PLASTIC, WIDTH)[8:]
    assert (counts[7], counts[8], counts[-1]) == (88, 134, 99_974)
    cutoffs = counts.copy()
    cutoffs[20] = 18_201
    plastic_counts = plastic_lexicographic_counts(48)
    assert plastic_counts[:WIDTH] == support_sizes(PLASTIC, WIDTH)
    assert all(count**2 > 2**j for j, count in enumerate(plastic_counts[:47], 1))
    assert plastic_counts[47] == 16_479_802 and plastic_counts[47]**2 < 2**48
    print("Plastic number first falls below the square-root threshold at width 48")
    winners = {n: [] for n in range(3, WIDTH + 1)}
    max_degree = max(d for n in winners for d in range(2, n)
                     if independent_set_bound(n, d) <= cutoffs[n - 1])
    assert max_degree == 6
    for degree in range(2, max_degree + 1):
        widths = [n for n in winners if degree < n and
                  independent_set_bound(n, degree) <= cutoffs[n - 1]]
        tested = 0
        for polynomial in candidates(degree):
            tested += 1
            lower = modular_sizes(polynomial, max(widths), max(cutoffs[n - 1] for n in widths))
            possible = [n for n in widths if lower[n - 1] <= cutoffs[n - 1]]
            if possible:
                exact = support_sizes(polynomial, max(possible), max(cutoffs[n - 1] for n in possible))
                for n in possible:
                    if n > len(exact):
                        continue  # Cardinality is nondecreasing as the word grows.
                    assert exact[n - 1] >= counts[n - 1], (n, polynomial)
                    if n == 21 and polynomial != PLASTIC:
                        assert exact[n - 1] > cutoffs[n - 1], (n, polynomial)
                    if exact[n - 1] == counts[n - 1]:
                        winners[n].append(polynomial)
        print(f"Degree {degree} checked {tested} polynomials")
    for n, found in winners.items():
        assert found == [GOLDEN if n <= 8 else PLASTIC], (n, found)
    print("Verified minima at widths 3 through 30")
    print(counts[2:])
    print("Outside the plastic class, width 21 gives at least 18,202 sums")


if __name__ == "__main__":
    main()
