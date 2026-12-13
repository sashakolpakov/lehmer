"""Check the coefficient parity obstruction against Mossinghoff's complete list."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from math import factorial
from pathlib import Path
import re
from urllib.request import urlopen


SOURCE = (
    "https://raw.githubusercontent.com/mossinghoff/Mahler-Measure-Database/"
    "598fbc5ba96de6094a67e9a928a6f48f4055e02c/AllSmallMeasures_200.txt"
)
DIGEST = "797a2b294bd36403bf5fd814922ec9b3e3f20c24096b2ae1281b416029470b9b"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", nargs="?", type=Path)
    args = parser.parse_args()
    if args.catalogue is None:
        with urlopen(SOURCE, timeout=30) as reply:
            data = reply.read()
    else:
        data = args.catalogue.read_bytes()
    if sha256(data).hexdigest() != DIGEST:
        raise ValueError("Catalogue digest does not match the published revision.")

    counts = Counter()
    row = re.compile(r"^\s*(\d+)\s+(1\.\d+)\s+\d+\s+([-\d\s]+)$")
    for line in data.decode().splitlines():
        match = row.fullmatch(line)
        if match is None:
            continue
        degree = int(match[1])
        if degree > 44:
            continue
        half = [int(value) for value in match[3].split()]
        if degree % 2 or len(half) != degree // 2 + 1 or half[0] != 1:
            raise ValueError(f"Unexpected coefficient format in {line}")
        coefficients = half + half[-2::-1]
        if all(coefficient % 2 == 0 for coefficient in coefficients[1::2]):
            raise ValueError(f"Polynomial is a square modulo two: {line}")
        counts[degree] += 1
    if sum(counts.values()) != 944:
        raise ValueError(f"Unexpected number of catalogue entries: {sum(counts.values())}")

    q = Fraction(81, 50)
    lower_y = Fraction(314159, 100000) ** 2 / q**2
    if sum(lower_y**j / factorial(j) for j in range(20)) <= 42:
        raise ValueError("Exponential lower bound failed.")
    theta_upper = 1 + Fraction(2, 42) / (1 - Fraction(1, 42) ** 3)
    if (q / theta_upper) ** 8 <= 32 or Fraction(1176, 1000) ** 4 <= q:
        raise ValueError("Fourth-power cutoff comparison failed.")
    if 5**184 <= 2**427 or 5**2 >= 2**5:
        raise ValueError("Complete-basis cutoff comparison failed.")
    print(f"Verified all {sum(counts.values())} catalogue rows through degree 44.")
    print("Every polynomial has an odd coefficient at an odd power.")
    print("Verified the rational comparisons at the cutoffs 81/50 and 1/191.")


if __name__ == "__main__":
    main()
