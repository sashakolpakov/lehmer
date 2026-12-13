"""Check nested affine images, dyadic layer counts, and threshold interlacing."""

from fractions import Fraction
from math import isqrt


def forward(values, modulus, unit=1):
    # Values are residues of the actual points times a common denominator.
    return {(2 * value + digit * unit) % modulus for value in values for digit in (0, 1)}


def capped_prime(lower):
    candidate = lower + (5 - lower) % 8
    while any(candidate % j == 0 for j in range(3, isqrt(candidate) + 1, 2)):
        candidate += 8
    return candidate


def check_window(length, tail):
    q = 2 ** (2 * length)
    denominator = q * 2 ** tail
    p = capped_prime(8 * denominator**2)
    inverse = pow(denominator, -1, p)
    base = {
        b * (denominator // 2**j)
        for j in range(length + 1, 2 * length + 1)
        for b in range(1, denominator, 2)
    }
    layers = []
    for t in range(tail + 1):
        layer = {
            h * denominator + r * 2 ** (tail - t)
            for h in range(2 ** (tail - t))
            for r in range(1, q, 2)
        }
        if t:
            assert forward(layer, p, denominator) == layers[t - 1]
        layers.append(layer)
    assert layers[0] <= base
    bridge = set().union(*layers[1:])
    assert len(bridge) < denominator // 2

    paths = {0}
    for endpoint in layers[-1]:
        value = endpoint * inverse % p
        while value:
            paths.add(value * denominator % p)
            value //= 2
    initial = base | bridge | paths
    reached = {0}
    until = {0}
    while until:
        until = (forward(until, p, denominator) & initial) - reached
        reached.update(until)
    assert reached == initial

    pure, core, added, active = base, set(base), paths, initial
    for k in range(length + 1):
        assert len(pure) == length * denominator // 2 + q - q // 2**k - 2**length + 2 ** (length-k)
        assert len(core) == (length*denominator + k*(denominator+q))//2 - 2**length + 2 ** (length-k)
        native = core | bridge
        assert native <= active
        assert active - native <= added
        assert len(added) <= 2**k * len(paths)
        successor = forward(active, p, denominator)
        assert active <= successor
        assert len(successor-active) <= (denominator+q)//2 + 2**(k+1) * len(paths)
        pure = forward(pure, p, denominator)
        core = core | pure
        active = successor
        added = forward(added, p, denominator)
    return p, len(initial), len(native)


def paley(points, p):
    squares = {a * a % p for a in range(1, p)}
    return [[0 if a == b else 1 if (a-b) % p in squares else -1 for b in points] for a in points]


def above_threshold(matrix, threshold):
    # A half-integer threshold cannot be an eigenvalue of any integral
    # principal submatrix. Exact unpivoted LDL therefore has nonzero pivots.
    rows = [[Fraction(x) - (threshold if i == j else 0) for j, x in enumerate(row)]
            for i, row in enumerate(matrix)]
    positive = 0
    for k, row in enumerate(rows):
        pivot = row[k]
        assert pivot
        positive += pivot > 0
        for i in range(k+1, len(rows)):
            multiple = rows[i][k] / pivot
            for j in range(i, len(rows)):
                rows[j][i] = rows[i][j] = rows[i][j] - multiple * row[j]
    return positive


def check_interlacing():
    maximum = 0
    for p in (5, 13, 29, 37):
        prefix = {0}
        for _ in range(p.bit_length()-1):
            after = forward(prefix, p)
            matrix = paley(sorted(prefix), p)
            opposite = [[-x for x in row] for row in matrix]
            for t in (Fraction(1, 2), Fraction(3, 2), Fraction(7, 2)):
                skew = abs(above_threshold(matrix, t)-above_threshold(opposite, t))
                assert skew <= len(after)-len(prefix)
                maximum = max(maximum, skew)
            prefix = after
    assert maximum
    return maximum


def check_lane_fiber():
    p, x = 61, 37
    assert next(i for i in range(1, p) if pow(x, i, p) == 1) == 20
    lane = sorted({0, 1, x*x % p, (1+x*x) % p})
    signs = (1, -1, -1, 1)
    assert lane == [0, 1, 27, 28]
    assert paley(lane, p) == [
        [int(i == j) - u*v for j, v in enumerate(signs)] for i, u in enumerate(signs)
    ]
    fibers = [sum((s-x*b) % p in lane for b in lane) for s in range(p)]
    assert fibers[0] == max(fibers) == 2
    assert sum(count > 0 for count in fibers) == 14


if __name__ == "__main__":
    check_lane_fiber()
    for length, tail in ((1, 2), (2, 4), (3, 4), (4, 5)):
        print("L, T, p, initial size, final native size:", length, tail, *check_window(length, tail))
    print("Largest certified finite eigenvalue count imbalance:", check_interlacing())
