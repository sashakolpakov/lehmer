"""Check the bounded-degree census for coefficient recurrences of order at most two.

Pass AllSmallMeasures_200.txt as an optional argument to use a local copy.
"""

import argparse
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-14"))
from verify_stable_degree_binary_cutoff import SMALL, catalogue


def full_column_rank(rows, columns):
    matrix = [list(map(Fraction, row)) for row in rows]
    for column in range(columns):
        pivot = next((i for i in range(column, len(matrix)) if matrix[i][column]), None)
        if pivot is None:
            return False
        matrix[column], matrix[pivot] = matrix[pivot], matrix[column]
        for i in range(column + 1, len(matrix)):
            scale = matrix[i][column] / matrix[column][column]
            if scale:
                for j in range(column, columns):
                    matrix[i][j] -= scale * matrix[column][j]
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue_file", type=Path, nargs="?")
    args = parser.parse_args()
    count = 0
    for degree, half in catalogue(SMALL, args.catalogue_file):
        if degree > 26:
            continue
        coefficients = half + half[-2::-1]
        for e in range(3):
            rows = [coefficients[i-e:i+1][::-1] for i in range(3, degree+e-2)]
            if not full_column_rank(rows, e + 1):
                raise ValueError(f"Rank failure for {half} with multiplier degree {e}")
        count += 1
    if count != 251:
        raise ValueError(f"Expected 251 catalogue representatives, found {count}")
    print("All 251 representatives have full column rank at each of the three multiplier degrees.")


if __name__ == "__main__":
    main()
