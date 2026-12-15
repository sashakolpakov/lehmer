"""Certify the degree-56 height threshold using integer arithmetic."""

from math import prod


WEIGHTS = {
    1: 31, 2: 20, 3: 22, 4: 14, 5: 18, 6: 6, 7: 14, 8: 5,
    9: 5, 10: 1, 11: 6, 13: 4, 14: 1, 17: 2, 19: 1, 23: 1,
}


def main():
    degree = sum(j * w for j, w in WEIGHTS.items())
    assert degree == 720
    coefficients = [1]
    for j, weight in WEIGHTS.items():
        for _ in range(4 * weight):
            coefficients += [0] * j
            for k in range(len(coefficients) - 1, j - 1, -1):
                coefficients[k] -= coefficients[k - j]
    assert len(coefficients) == 4 * degree + 1
    norm_bound = len(coefficients) * sum(t * t for t in coefficients)
    assert 2 * 917**8 < 1000**8
    numerator = prod((1000**j - 917**j)**w for j, w in WEIGHTS.items())
    denominator = 1000**degree
    left = 2**180 * norm_bound**3 * numerator**4
    right = denominator**4
    assert 4000 * left < right
    print(f"Auxiliary degree {degree}, fourth-power degree {len(coefficients)-1}.")
    print("The cleared integer ratio is below 1/4000.")


if __name__ == "__main__":
    main()
