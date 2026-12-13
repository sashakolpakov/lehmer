"""Certify the root-modulus comparisons for the augmented fifth-stride test."""

import argparse
from collections import Counter
from hashlib import sha256
from math import comb
from pathlib import Path
import re
from urllib.request import urlopen


BASE = (
    "https://raw.githubusercontent.com/mossinghoff/Mahler-Measure-Database/"
    "598fbc5ba96de6094a67e9a928a6f48f4055e02c/"
)
CATALOGUES = {
    "AllSmallMeasures_200.txt": "797a2b294bd36403bf5fd814922ec9b3e3f20c24096b2ae1281b416029470b9b",
    "BestByDegree_200.txt": "526adc84ba32878d12abddefbb60a56ee73e2a4bc56660c532238a1ecfd6dffe",
}
ROW = re.compile(r"\s*(\d+)\s+1\.\d+\s+\d+\s+([-\d\s]+)")


def catalogue_rows(name, directory):
    if directory is None:
        with urlopen(BASE + name, timeout=30) as reply:
            data = reply.read()
    else:
        data = (directory / name).read_bytes()
    if sha256(data).hexdigest() != CATALOGUES[name]:
        raise ValueError(f"Catalogue checksum mismatch for {name}")
    for line in data.decode().splitlines():
        match = ROW.fullmatch(line)
        if match:
            degree = int(match[1])
            half = [int(word) for word in match[2].split()]
            if degree % 2 or half[0] != 1 or len(half) != degree // 2 + 1:
                raise ValueError(f"Malformed reciprocal polynomial in {line}")
            yield degree, half + half[-2::-1]


def squared_roots(coefficients):
    # f(Y)f(-Y) has only even powers and our polynomials have even degree.
    degree = len(coefficients) - 1
    result = []
    for i in range(degree + 1):
        target = 2 * i
        first = max(0, target - degree)
        last = min(degree, target)
        value = sum(
            (-1)**j * coefficients[j] * coefficients[target - j]
            for j in range(first, last + 1)
        )
        result.append(value)
    return result


def classify(coefficients):
    degree = len(coefficients) - 1
    power = 1
    for _ in range(19):
        # Compare M(f)^5 with 263/100 without root approximations.
        index = max(range(degree + 1), key=lambda j: abs(coefficients[j]))
        coefficient_bound = abs(coefficients[index])**5 * 100**power
        measure_cutoff = comb(degree, index)**5 * 263**power
        if coefficient_bound > measure_cutoff:
            return "large measure"
        squared_norm = sum(value * value for value in coefficients)
        if squared_norm**5 * 100**(2 * power) < 263**(2 * power):
            if abs(coefficients[-2])**5 > degree**5 * 2**power:
                return "one large modulus"
            if abs(coefficients[-3])**4 > comb(degree, 2)**4 * 2**power:
                return "large pair product"
        coefficients = squared_roots(coefficients)
        power *= 2
    raise ValueError("Root-squaring certificates did not separate the thresholds")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--directory", type=Path, help="read both pinned catalogues from this directory"
    )
    args = parser.parse_args()
    small_rows = Counter()
    large_rows = 0
    all_rows = catalogue_rows("AllSmallMeasures_200.txt", args.directory)
    for degree, coefficients in all_rows:
        if degree <= 44:
            result = classify(coefficients)
            if result == "large measure":
                large_rows += 1
            else:
                small_rows[degree, result] += 1
    expected = Counter({
        (10, "one large modulus"): 1, (14, "one large modulus"): 2,
        (18, "one large modulus"): 1, (18, "large pair product"): 1,
        (20, "large pair product"): 1, (22, "large pair product"): 1,
        (28, "large pair product"): 1,
    })
    if large_rows != 936 or small_rows != expected:
        raise ValueError(f"Unexpected degree-44 counts: {large_rows}, {small_rows}")
    degrees = []
    for degree, coefficients in catalogue_rows("BestByDegree_200.txt", args.directory):
        if 46 <= degree <= 54:
            if classify(coefficients) != "large measure":
                raise ValueError(f"The optimal degree-{degree} polynomial is too small")
            degrees.append(degree)
    if degrees != [46, 48, 50, 52, 54]:
        raise ValueError(f"Unexpected degrees in the list of minima: {degrees}")
    print(
        "Through degree 44, 936 polynomials exceed the measure cutoff, "
        "4 have a large modulus, and 4 have a large pair product."
    )
    print("The primitive degree minima at 46, 48, 50, 52, and 54 exceed the cutoff.")


if __name__ == "__main__":
    main()
