"""Check the torsion points and constants for the critical Boyd cutoff."""

from collections import Counter
from fractions import Fraction
from math import gcd

import numpy as np
from flint import fmpz_poly


def possible_orders():
    """Return the pairs of torsion coordinate orders, each known to be <= 30."""
    x = fmpz_poly([0, 1])
    leading, middle, constant = x * (1 + x), 1 + x + x**2, 1 + x
    previous, trace = fmpz_poly([2]), -middle
    resultants = {}
    orders = set()
    for n in range(1, 31):
        if n > 1:
            previous, trace = trace, -middle * trace - leading * constant * previous
        # Res_Y(B, Y^n - 1), followed by exact cyclotomic division in Z[X].
        value = leading**n + constant**n - trace
        for k in range(1, n):
            if n % k == 0:
                value, remainder = divmod(value, resultants[k])
                assert remainder == 0
        resultants[n] = value
        for m in range(1, 31):
            if value % fmpz_poly.cyclotomic(m) == 0:
                orders.add((m, n))
    return orders


def torsion_points():
    orders = possible_orders()
    period = 420
    assert all(period % m == 0 and period % n == 0 for m, n in orders)
    x = fmpz_poly([0, 1])
    modulus = fmpz_poly.cyclotomic(period)
    roots = [x**j % modulus for j in range(period)]
    coordinate_orders = {order for pair in orders for order in pair}
    angles = {
        order: [i for i in range(period) if period // gcd(i, period) == order]
        for order in coordinate_orders
    }
    points = []
    counts = Counter()
    for m, n in sorted(orders):
        for i in angles[m]:
            for j in angles[n]:
                k = (i + j) % period
                if 1 + roots[i] + roots[-i] + roots[j] + roots[-j] + roots[k] + roots[-k] != 0:
                    continue
                dx = roots[i] - roots[-i] + roots[k] - roots[-k]
                dy = roots[j] - roots[-j] + roots[k] - roots[-k]
                assert dy != 0
                pivot = next(h for h in range(modulus.degree()) if dy[h])
                assert dx * dy[pivot] != dy * dx[pivot]
                points.append((i, j))
                counts[m, n] += 1
    assert counts == {(3, 12): 4, (5, 30): 8, (7, 7): 12, (12, 3): 4,
                      (12, 12): 4, (30, 5): 8, (30, 30): 8}
    assert len(points) == 48
    return points


def check_periodic_grid(points):
    period = 420
    a, b = np.ogrid[:period, :period]
    primitive = np.gcd(np.gcd(a, b), period) == 1
    for s in (0, period // 2):
        for t in (0, period // 2):
            counts = np.zeros((period, period), dtype=np.int16)
            for i, j in points:
                counts += ((i - s) * b - (j - t) * a) % period == 0
            assert set(np.unique(counts[primitive])) == {0, 4, 6, 8, 10, 14}


def check_cutoff():
    a = 3000
    circle_gain = (Fraction(3, 2) - Fraction(50, a)) / (8 + Fraction(288, a))
    assert circle_gain > Fraction(183, 1000)
    assert Fraction(547, 10)**2 < a
    assert Fraction(97, 547) + Fraction(1, a*a) < Fraction(178, 1000)
    assert Fraction(183 - 178, 1000) == Fraction(1, 200)
    count = 4 * sum(1 for i in range(1, a // 2)
                    for j in range(i, a - i) if gcd(i, j) == 1)
    assert count == 5_470_776
    return count


if __name__ == "__main__":
    check_periodic_grid(torsion_points())
    print("48 simple torsion points; at most 14 on a signed primitive section")
    print(f"Critical cutoff A >= 3000; {check_cutoff():,} signed inputs below it")
