"""Check signed triples representing two through primitive span 60.

Requires python-flint. The polynomials and their gcds use exact integer
arithmetic. Coefficients are in ascending degree order.
"""

from itertools import combinations, product
from math import gcd

from flint import fmpz_poly


def main():
    variable = fmpz_poly([0, 1])
    powers = [variable**j for j in range(61)]
    torsion_polynomial = powers[6] - 1
    checked = 0
    for c in range(3, len(powers)):
        for a, b in combinations(range(1, c), 2):
            if gcd(a, b, c) != 1:
                continue
            for e, f, h in product((-1, 1), repeat=3):
                host = -2 + e*powers[a] + f*powers[b] + h*powers[c]
                reverse = h + f*powers[c-b] + e*powers[c-a] - 2*powers[c]
                common = host.gcd(reverse)
                if torsion_polynomial % common:
                    raise ArithmeticError((a, b, c, e, f, h, common))
                checked += 1
    if checked != 231008:
        raise ArithmeticError(f"Unexpected census size {checked}")
    print(f"All {checked} primitive signed triples have gcd dividing T^6-1.")


if __name__ == "__main__":
    main()
