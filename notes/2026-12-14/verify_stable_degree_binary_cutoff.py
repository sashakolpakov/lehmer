"""Certify the finite comparisons for the binary support cutoff at stable degree 55.

Usage: python3 verify_stable_degree_binary_cutoff.py [AllSmallMeasures_200.txt]
       [--minima BestByDegree_200.txt]. Omitted files are downloaded.
"""

import argparse
import re
from fractions import Fraction
from hashlib import sha256
from math import comb, factorial
from pathlib import Path
from urllib.request import urlopen


BASE = (
    "https://raw.githubusercontent.com/mossinghoff/Mahler-Measure-Database/"
    "598fbc5ba96de6094a67e9a928a6f48f4055e02c/"
)
SMALL = "AllSmallMeasures_200.txt"
MINIMA = "BestByDegree_200.txt"
CHECKSUM = {
    SMALL: "797a2b294bd36403bf5fd814922ec9b3e3f20c24096b2ae1281b416029470b9b",
    MINIMA: "526adc84ba32878d12abddefbb60a56ee73e2a4bc56660c532238a1ecfd6dffe",
}
ROW = re.compile(r"\s*(\d+)\s+1\.\d+\s+\d+\s+([-\d\s]+)")
SALEM = {
    10: (1, 1, 0, -1, -1, -1),
    14: (1, 0, 0, 1, -1, 0, 0, -1),
    18: (1, 1, 1, 1, 0, 0, -1, -1, -1, -1),
}
CUTOFF = Fraction(961, 800)
LEHMER_UPPER = Fraction(11763, 10000)


def catalogue(name, path):
    if path is None:
        with urlopen(BASE + name, timeout=30) as response:
            data = response.read()
    else:
        data = path.read_bytes()
    if sha256(data).hexdigest() != CHECKSUM[name]:
        raise ValueError(f"Unexpected catalogue checksum for {name}")
    for line in data.decode().splitlines():
        match = ROW.fullmatch(line)
        if match:
            d = int(match[1])
            half = tuple(map(int, match[2].split()))
            if d % 2 or len(half) != d // 2 + 1 or half[0] != 1:
                raise ValueError(f"Malformed reciprocal polynomial: {line}")
            yield d, half


def squared_roots(p):
    # The coefficient of X^(2i) in p(X)p(-X) is the coefficient of X^i
    # in the monic polynomial for the squared roots (degree is even).
    d = len(p) - 1
    low = [
        sum((-1)**j * p[j] * p[2*i - j] for j in range(2*i + 1))
        for i in range(d // 2 + 1)
    ]
    return low + low[-2::-1]


def power_witness(p):
    d = len(p) - 1
    binomials = [comb(d, i) for i in range(d // 2 + 1)]
    num, den = CUTOFF.numerator, CUTOFF.denominator
    for step in range(17):
        # |c_i| <= binom(d,i) M(p_original)^(2^step).
        if any(abs(c) * den > b * num for c, b in zip(p, binomials)):
            return 2**step
        if step < 16:
            p = squared_roots(p)
            num, den = num**2, den**2
    raise ValueError(f"No strict measure certificate for degree {d}")


def trace_value(half, y):
    # For y=x+1/x this evaluates x^(-d/2) p(x).
    prev, curr = 2, y
    total = half[-1]
    for c in reversed(half[:-1]):
        total += c * curr
        prev, curr = curr, y*curr - prev
    return total


def check_salem(d, half):
    # Find d/2-1 distinct real trace roots in (-2,2) by sign changes.
    values = [trace_value(half, Fraction(i, 64)) for i in range(-128, 129)]
    signs = [v > 0 for v in values if v]
    changes = sum(a != b for a, b in zip(signs, signs[1:]))
    if not values[0] or not values[-1] or changes != d // 2 - 1:
        raise ValueError(f"Interior trace-root certificate failed in degree {d}")
    # Bracket the remaining reciprocal pair, allowing either sign of x.
    lo, hi = (1, LEHMER_UPPER) if d == 10 else (LEHMER_UPPER, CUTOFF)
    low_trace, high_trace = lo + Fraction(1, lo), hi + 1/hi
    if not any(trace_value(half, s*low_trace) * trace_value(half, s*high_trace) < 0
               for s in (-1, 1)):
        raise ValueError(f"Exterior root bracket failed in degree {d}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", nargs="?", type=Path)
    parser.add_argument("--minima", type=Path)
    args = parser.parse_args()
    rows = [(d, h) for d, h in catalogue(SMALL, args.catalogue) if d <= 44]
    minima = [(d, h) for d, h in catalogue(MINIMA, args.minima) if 46 <= d <= 54]
    if len(set(rows)) != 944 or len(rows) != 944:
        raise ValueError("Unexpected catalogue coverage through degree 44")
    if [d for d, _ in minima] != list(range(46, 55, 2)):
        raise ValueError("Unexpected catalogue coverage")
    survivors = {}
    largest_power = 0
    for d, half in rows + minima:
        if SALEM.get(d) == half:
            check_salem(d, half)
            survivors[d] = half
        else:
            largest_power = max(largest_power, power_witness(half + half[-2::-1]))
    if survivors != SALEM:
        raise ValueError("Missing Salem representative")

    # psi(sqrt(v)) = sum_{j>=1} v^j / ((2j)(2j-1)), all terms positive.
    v = 1 - 1/CUTOFF**2
    t = Fraction(1624, 10000)
    if sum(v**j / (2*j*(2*j-1)) for j in range(1, 5)) <= t:
        raise ValueError("Binary entropy comparison failed")
    if sum(t**j / factorial(j) for j in range(4)) <= LEHMER_UPPER:
        raise ValueError("Exponential comparison failed")
    print(f"941 of 944 rows through degree 44 and all five degree minima exceed {CUTOFF}.")
    print(f"Largest root power used: {largest_power}.")
    print("Degrees 10, 14, 18 each have one exterior root; degree 10 has the smallest measure.")
    print(f"Verified g(log({CUTOFF})) > {t} > log({LEHMER_UPPER}) > log(Lehmer's number).")


if __name__ == "__main__":
    main()
