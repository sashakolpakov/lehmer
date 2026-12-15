"""Verify the extra parity factor using a finite graph and rational arithmetic."""

from collections import deque
from fractions import Fraction
from itertools import product
from math import comb


POLYNOMIAL = (1, 0, -2, -1, 1, 1, 1)
CENTER = (-445274, 1354723)
DENOMINATOR = 10**6
RADIUS = Fraction(1, 10**5)


def verify_polynomial():
    # A reducible degree-six polynomial has a monic factor of degree at most three.
    for degree in (1, 2, 3):
        for lower in product(range(23), repeat=degree):
            remainder = list(POLYNOMIAL)
            for top in range(6, degree - 1, -1):
                factor = remainder[top]
                for j, coefficient in enumerate(lower):
                    i = top - degree + j
                    remainder[i] = (remainder[i] - factor * coefficient) % 23
            assert any(remainder[:degree])
    host = [0] * 9
    for i, a in enumerate(POLYNOMIAL):
        for j, b in enumerate((1, -1, 1)):
            host[i+j] += a*b
    assert max(map(abs, host)) == 1
    assert sum((a % 2) << i for i, a in enumerate(host)) == 367


def center_powers():
    # The i-th pair divided by DENOMINATOR**i represents center**i.
    powers = [(1, 0)]
    for _ in range(len(POLYNOMIAL) - 1):
        a, b = powers[-1]
        x, y = CENTER
        powers.append((a * x - b * y, a * y + b * x))
    return powers


POWERS = center_powers()


def evaluate_at_center(coefficients):
    # Both output coordinates have the same denominator.
    degree = len(coefficients) - 1
    real = imag = 0
    for i, coefficient in enumerate(coefficients):
        scale = coefficient * DENOMINATOR ** (degree - i)
        real += scale * POWERS[i][0]
        imag += scale * POWERS[i][1]
    return real, imag, DENOMINATOR**degree


def verify_root_disk():
    taylor = []
    for j in range(len(POLYNOMIAL)):
        coeffs = [comb(i, j) * POLYNOMIAL[i] for i in range(j, len(POLYNOMIAL))]
        a, b, q = evaluate_at_center(coeffs)
        taylor.append((Fraction(abs(a), q), Fraction(abs(b), q)))
    rest = sum((a + b) * RADIUS**j for j, (a, b) in enumerate(taylor) if j != 1)
    assert rest < max(taylor[1]) * RADIUS
    square = Fraction(sum(x*x for x in CENTER), DENOMINATOR**2)
    assert (Fraction(1415, 1000) + RADIUS)**2 < square < (2 - RADIUS)**2


def allowed(state):
    # For a carry on a true return, evaluation at the certified root has
    # modulus < 5/2. Bound evaluation error across its rational disk.
    a, b, q = evaluate_at_center(state)
    error = sum(i * abs(c) * 2**(i-1) for i, c in enumerate(state) if i)
    bound = q * (Fraction(5, 2) + RADIUS * error)
    return (a*a + b*b) * bound.denominator**2 <= bound.numerator**2


def polynomial_gcd(a, b):
    # Bits from low to high are coefficients in F_2[X].
    while b:
        while a and a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def return_graph():
    zero = (0,) * (len(POLYNOMIAL) - 1)
    words = {zero: 0}
    incoming = {zero: []}
    edges = []
    queue = deque([zero])
    while queue:
        v = queue.popleft()
        shifted = [(v[i - 1] if i else 0) - v[-1] * POLYNOMIAL[i]
                   for i in range(len(v))]
        for digit in (-1, 0, 1):
            u = (shifted[0] + digit, *shifted[1:])
            if u not in words:
                if not allowed(u):
                    continue
                words[u] = (words[v] << 1) ^ (digit & 1)
                incoming[u] = []
                queue.append(u)
            incoming[u].append(v)
            edges.append((v, digit, u))
    core = {zero}
    queue.append(zero)
    while queue:
        for v in incoming[queue.popleft()]:
            if v not in core:
                core.add(v)
                queue.append(v)
    g = 0
    for v, digit, u in edges:
        if v in core and u in core:
            g = polynomial_gcd(g, (words[v] << 1) ^ (digit & 1) ^ words[u])
    assert g == 367
    return len(words), len(core), g


if __name__ == "__main__":
    verify_polynomial()
    verify_root_disk()
    print(return_graph())
