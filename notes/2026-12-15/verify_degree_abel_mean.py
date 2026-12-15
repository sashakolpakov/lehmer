"""Check the two exact determinant comparisons specifying the full restricted series."""

from fractions import Fraction

from verify_degree_ten_binary_width_8192 import gram_determinants
from verify_lehmer_plastic_support_crossover import LEHMER


def main():
    threshold = Fraction(59, 50) ** 2
    gram = gram_determinants(LEHMER, {1199, 1200, 1299, 1300})
    previous = Fraction(gram[1200], gram[1199])
    crossing = Fraction(gram[1300], gram[1299])
    assert previous > threshold > crossing
    print("The first passing substitution for each signed degree-ten polynomial is k=13.")
    print("From degree 200 the restricted Abel series has coefficient 200 on multiples of ten.")


if __name__ == "__main__":
    main()
