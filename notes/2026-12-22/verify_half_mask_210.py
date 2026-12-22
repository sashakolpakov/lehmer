"""Integer certificate for matching-at-half-the-positions-and-the-entropy-of-210-roots.md."""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial, prod

SCALE = 10**15
DEN = 4**6
NEIGHBORS = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))


@lru_cache(None)
def log_lower(n):
    """Return a lower bound for SCALE * ln(n), within 1000 units."""
    assert 1 <= n <= 2 * 10**7
    e = n.bit_length() - 1
    a, b = n - 2**e, n + 2**e
    # y=a/b lies in [0,1/3). Floor each term of 2 atanh(y).
    return e * LOG_TWO + sum(
        (2 * SCALE * a**j) // (j * b**j) for j in range(1, 38, 2)
    )


LOG_TWO = sum((2 * SCALE) // (j * 3**j) for j in range(1, 38, 2))
# At most 19 units of rounding per series and less than one unit of tail.
assert F(2 * SCALE, 3**39) / (1 - F(1, 9)) < 1
assert 20 * ((2 * 10**7).bit_length()) < 1000
assert log_lower(4) + 1000 - log_lower(3) < SCALE * F(288, 1000)


def root_upper(n, degree):
    """Integer upper bound for SCALE * n**(1/degree)."""
    lo, hi = 0, SCALE * max(1, n)
    target = n * SCALE**degree
    while lo < hi:
        mid = (lo + hi) // 2
        if mid**degree < target:
            lo = mid + 1
        else:
            hi = mid
    return hi


def observations():
    """Yield multiplicity of retained counts and base point, and its neighborhood."""
    for counts in product(range(3), repeat=3):
        w = prod(comb(2, i) for i in counts) * 2**(6 - sum(counts))
        hist = Counter()
        for x, y, z in product(*(range(i + 1) for i in counts)):
            hist[x - z, y - z] += prod(
                comb(i, j) for i, j in zip(counts, (x, y, z))
            )
        for (x, y), m in hist.items():
            neighbors = tuple(hist[x + i, y + j] for i, j in NEIGHBORS)
            offsets = {(a - x, b - y) for a, b in hist if a != x or b != y}
            yield w, m, neighbors, offsets


def check():
    obs = list(observations())
    assert sum(w * m for w, m, _, _ in obs) == DEN
    assert max(m for _, m, _, _ in obs) == 10
    H = 3 * (LOG_TWO + 1000) - sum(
        F(w * m * log_lower(m), DEN) for w, m, _, _ in obs
    )
    assert H < F(1715036, 10**6) * SCALE

    shift = Counter()
    transitions = Counter()
    for w, m, t, offsets in obs:
        for v in offsets:
            shift[v] += w * m
        if t[0]:
            transitions[m, t[0]] += w
    assert len(shift) <= 80 and max(shift.values()) < DEN * F(55, 100)
    assert 80 * 6 * F(55, 100)**35 < F(1, 10**6)

    triangle = sum(w * root_upper(m * t[0] * t[1], 3) for w, m, t, _ in obs)
    assert triangle < SCALE * DEN * F(378, 1000)
    for j, cut in ((2, 206), (3, 127)):
        pair = sum(w * root_upper(t[0] * t[j], 2) for w, _, t, _ in obs)
        assert pair < SCALE * DEN * F(cut, 1000)

    # Ratios t[0]/m multiply for independent columns.
    current = Counter({(1, 1): 1})
    for q in range(1, 8):
        following = Counter()
        for (x, y), a in current.items():
            for (m, v), w in transitions.items():
                following[x * m, y * v] += a * w
        current = following
        if q not in (5, 7):
            continue
        single = 6 * sum(
            a * x * (log_lower(x + y) - log_lower(x) - 1000)
            for (x, y), a in current.items()
        )
        cut = F(143899 if q == 5 else 37707, 10**6)
        assert single > cut * SCALE * DEN**q
        loss = (
            cut - 6 * F(288, 1000) * F(378, 1000)**q
            - 3 * F(206, 1000)**q - F(3, 2) * F(127, 1000)**q
        )
        assert loss > F(1294 if q == 5 else 357, 10000)

    bound = (35 * F(1715036, 10**6) - 7 * F(1294, 10000)
             - 5 * F(357, 10000) + F(1, 10**6)) / 210
    assert bound < F(28068, 100000)

    # gamma < H_N - ln N. The odd Taylor polynomial bounds exp(-t) below.
    gamma_upper = sum((SCALE + j - 1) // j for j in range(1, 2**17 + 1))
    gamma_upper -= 17 * LOG_TWO
    g = F(57722, 100000)
    assert gamma_upper < SCALE * g
    assert sum((-g)**j / factorial(j) for j in range(12)) / 2 > F(28072, 100000)
    print("Certified h_210(1,1/2) < 0.28068 < 0.28072 < exp(-gamma)/2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    check()
