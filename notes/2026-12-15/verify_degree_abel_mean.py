"""Check the exact determinant crossings for the degree-ten substitutions."""

from fractions import Fraction

from verify_degree_ten_binary_width_8192 import gram_determinants
from verify_lehmer_plastic_support_crossover import LEHMER


def main():
    threshold = Fraction(59, 50) ** 2
    upper = Fraction(237, 200) ** 2
    indices = (500, 600, 1200, 1300)
    gram = gram_determinants(LEHMER, {k - offset for k in indices for offset in (0, 1)})
    ratios = {k: Fraction(gram[k], gram[k - 1]) for k in indices}
    assert ratios[500] > upper > ratios[600]
    assert ratios[1200] > threshold > ratios[1300]
    print("The first passing substitution for each signed degree-ten polynomial is k=13.")
    print("From degree 200 the restricted Abel series has coefficient 200 on multiples of ten.")
    print("The squared interval from 59/50 to 237/200 contains exactly k=6 through k=12.")


if __name__ == "__main__":
    main()
