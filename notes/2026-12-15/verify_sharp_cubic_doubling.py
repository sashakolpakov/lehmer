"""Certify the four limiting ordinary doubling ratios at cubic Pisot units."""

from collections import defaultdict, deque
from fractions import Fraction
from math import gcd


# The cubic is x^3 - a*x^2 - b*x - 1. Each proposed limit lies between
# the last integer in its row divided by 10^8 and that value plus 10^-8.
CASES = [(0, 1, 1324, 815833447), (1, 0, 1465, 822055225),
         (1, 1, 1839, 876437612), (2, -1, 1754, 885614343)]


def evaluate(poly, x):
    value = 0
    for digit in reversed(poly):
        value = value*x + digit
    return value


def root_box(a, b, denominator):
    lower, upper = denominator, 2*denominator
    while upper-lower > 1:
        middle = (lower+upper)//2
        if middle**3-a*middle**2*denominator-b*middle*denominator**2 < denominator**3:
            lower = middle
        else:
            upper = middle
    return lower, upper


def carry_transitions(a, b, cap):
    """Keep all reachable carries that can return to zero."""
    scale = 10**7
    lower, upper = root_box(a, b, scale)

    def may_return(p, q, r):
        if max(abs(p), abs(q), abs(r)) > 256*cap:
            return False
        linear = (q*scale*lower, q*scale*upper)
        square = (r*lower**2, r*upper**2)
        low = p*scale**2 + min(linear) + min(square)
        high = p*scale**2 + max(linear) + max(square)
        return low*(lower-scale) <= cap*scale**3 and high*(lower-scale) >= -cap*scale**3

    carries = [(0, 0, 0)]
    indices = {carries[0]: 0}
    rows = []
    predecessors = defaultdict(list)
    for i, (p, q, r) in enumerate(carries):
        row = []
        for digit in range(-cap, cap+1):
            dest = (r+digit, p+b*r, q+a*r)
            if not may_return(*dest):
                row.append(-1)
                continue
            if dest not in indices:
                indices[dest] = len(carries)
                carries.append(dest)
            j = indices[dest]
            row.append(j)
            predecessors[j].append(i)
        rows.append(row)
    live = {0}
    pending = deque([0])
    while pending:
        for i in predecessors[pending.popleft()]:
            if i not in live:
                live.add(i)
                pending.append(i)
    index = {v: i for i,v in enumerate(sorted(live))}
    return [[1 << index[j] if j in index else 0 for j in rows[i]] for i in sorted(live)]


def word_automaton(a, b, cap):
    """Count just the lexicographically least word at each endpoint."""
    edges = carry_transitions(a, b, cap)
    start = [0]*(cap+1)
    moves = []
    for i, row in enumerate(edges):
        possible = [0]*(cap+1)
        for letter in range(cap+1):
            for other in range(cap+1):
                dest = row[cap+letter-other]
                possible[letter] |= dest
                if i == 0 and other < letter:
                    start[letter] |= dest
        moves.append(possible)
    states, index, transitions = [0], {0: 0}, []
    for mask in states:
        destinations = start.copy()
        while mask:
            bit = mask & -mask
            mask -= bit
            possible = moves[bit.bit_length()-1]
            for letter, dest in enumerate(possible):
                destinations[letter] |= dest
        row = []
        for dest in destinations:
            if dest & 1:  # A smaller word already reaches the same point.
                row.append(-1)
                continue
            if dest not in index:
                index[dest] = len(states)
                states.append(dest)
            row.append(index[dest])
        transitions.append(row)
    # Merge states accepting the same future suffix language.
    classes = [0]*len(states)
    while True:
        signatures = {}
        refined = []
        for row in transitions:
            signature = tuple(classes[j] if j >= 0 else -1 for j in row)
            if signature not in signatures:
                signatures[signature] = len(signatures)
            refined.append(signatures[signature])
        if classes == refined:
            return list(signatures)
        classes = refined


def verify_series(rows, numerator, denominator):
    start = max(len(numerator), len(denominator)-1)
    population = [1] + [0]*(len(rows)-1)
    counts = []
    for n in range(start+len(rows)):
        counts.append(sum(population))
        coefficient = sum(c*counts[n-i] for i,c in enumerate(denominator[:n+1]))
        assert coefficient == (numerator[n] if n < len(numerator) else 0)
        following = [0]*len(rows)
        for count, row in zip(population, rows):
            for j in row:
                if j >= 0:
                    following[j] += count
        population = following


def divide_monic(f, factor):
    quotient = [0]*(len(f)-len(factor)+1)
    rest = list(f)
    for i in reversed(range(len(quotient))):
        quotient[i] = rest.pop()
        for j, c in enumerate(factor[:-1]):
            rest[i+j] -= c*quotient[i]
    assert not any(rest)
    return quotient


def count_outside(poly, radius):
    """Schur recursion for the number of roots outside |z|=radius."""
    m = len(poly)-1
    p = [v*radius.numerator**i * radius.denominator**(m-i) for i,v in enumerate(poly)]
    reversals = []
    while len(p) > 1:
        assert abs(p[0]) != abs(p[-1])
        if abs(p[0]) > abs(p[-1]):
            reversals.append(len(p)-1)
        reduced = [p[-1]*v-p[0]*w for v,w in zip(p[1:],p[-2::-1])]
        content = gcd(*reduced)
        p = [v//content for v in reduced]
    outside = 0
    for degree in reversed(reversals):
        outside = degree-outside
    return outside


def multiply_box(a, b):
    values = [x*y for x in a for y in b]
    return min(values), max(values)


def evaluate_box(poly, x):
    left, right = 0, 0
    for digit in reversed(poly):
        lo, hi = multiply_box((left,right), x)
        left, right = lo+digit, hi+digit
    return left, right


def divide_box(num, den):
    assert den[0]*den[1] > 0
    return multiply_box(num, (1/den[1],1/den[0]))


def main():
    for a,b,lower,mark in CASES:
        low, high = root_box(a, b, 2**160)
        reciprocal = (Fraction(2**160,high), Fraction(2**160,low))
        cubic = [-1,-b,-a,1]
        radius = Fraction(lower,1000)
        assert evaluate(cubic, radius) < 0
        residues = []
        sizes = []
        for cap in (1,2):
            rows = word_automaton(a, b, cap)
            sizes.append(len(rows))
            num, den = SERIES[a,b,cap]
            verify_series(rows, num, den)
            other_poles = divide_monic(den[::-1], cubic)
            assert count_outside(other_poles, radius) == 0
            if (a,b) == (0,1):
                assert count_outside(other_poles, Fraction(231,200)) == (1 if cap == 1 else 0)
                if cap == 1:
                    left, right = Fraction(1158,1000), Fraction(1159,1000)
                    assert evaluate(other_poles,left)*evaluate(other_poles,right) < 0
                    for _ in range(160):
                        mid = (left+right)/2
                        if evaluate(other_poles,left)*evaluate(other_poles,mid) < 0:
                            right = mid
                        else:
                            left = mid
                    root = (1/right,1/left)
                    dpoly = [i*v for i,v in enumerate(den) if i > 0]
                    subleading = divide_box(evaluate_box([-v for v in num],root),
                                            multiply_box(root,evaluate_box(dpoly,root)))
                    assert subleading[1] < -64
            derivative = [i*v for i,v in enumerate(den) if i > 0]
            value = evaluate_box([-v for v in num], reciprocal)
            slope = multiply_box(reciprocal, evaluate_box(derivative, reciprocal))
            residues.append(divide_box(value,slope))
        lo, hi = divide_box(residues[1],residues[0])
        assert mark < 10**8*lo <= 10**8*hi < mark+1
        print(f'(a,b)=({a},{b}), {sizes} states, limit in ({mark}/10^8,{mark+1}/10^8)')


# Proposed numerator and denominator coefficients in ascending order.
# Their complete identities are checked from the automata in verify_series.
SERIES = {
    (0, 1, 1): (
        [1, -1, 0, 1, 0, 0, -1, 1, 1, -2, 1, 0, 0, 0, -1, 2, -1, -1, 1, 0, 1, -2, 0, 2, 0, 0, -2, 2, 2, 0, -2, 0, 4, 2, -2, -2],
        [1, -3, 2, 1, 0, -2, 1, 0, 0, -2, 6, -4, -2, -1, 6, -1, -3, -2, 5, -2, 1, -3, 4, -3, 1, -1, 2, -1],
    ),
    (0, 1, 2): (
        [1, 1, 3, 10, 7, 12, 4, 12, 16, 17, 13, 7, -2, 14, -1, 9, -2, 1],
        [1, -2, 0, 1, 1, -1, 0, 0, 0, -3, 6, 0, -3, -4, 5, 0, -1, -1, 1],
    ),
    (1, 0, 1): (
        [1, -1, 1, 0, 0, -1, 2, -2, 2],
        [1, -3, 3, -2, 2, -3, 6, -7, 7, -7, 4, -2, 1],
    ),
    (1, 0, 2): (
        [1, -1, 3, 4, -8, 11, -6, 2, -12, 16, -6, -4, 10, -6, 2, -12, 16, -6, -4, 10, -6, 2, -12, 16, -6, -4, 10, -6, 2, -12, 16, -6, -4, 10, -6, 3, -13, 19, -2, -12, 25, -16, 16, -8, 0, 40, -40, 56, -32, 16, 72, -80, 152, -104, 56, -32, -48, 32, -64, 48, -32, 16, -16],
        [1, -4, 6, -5, 4, -5, 9, -12, 10, -8, 6, -2, -2, 8, -12, 10, -8, 6, -2, -2, 8, -12, 10, -8, 6, -2, -2, 8, -12, 10, -8, 6, -2, -2, 8, -11, 6, -2, 1, 2, -3, 1],
    ),
    (1, 1, 1): (
        [1],
        [1, -2, 0, 0, 1],
    ),
    (1, 1, 2): (
        [1, -1, 2, 2, -1, -3, 0, 4, 0, -4, 0, 4, 1, -5, 2, 10, -5, 1, 16, 0, 0, -8],
        [1, -4, 5, -4, 9, -12, 5, -4, 12, -12, 4, -4, 13, -16, 9, -4, 5, -4, 1],
    ),
    (2, -1, 1): (
        [1, -1, -1, 2, 0, -2, 2],
        [1, -3, 1, 4, -4, 0, 4, -5, 3, -1],
    ),
    (2, -1, 2): (
        [1, -1, 2, 5, 4, -8, 13, -3, 15, -2, -3, 4, 4, 1],
        [1, -4, 5, -1, -3, 4, -3, -2, 12, -19, 19, -15, 8, -3, 1],
    ),
}


if __name__ == "__main__":
    main()
