"""Check the finite golden-ratio calibration of the prime determinant formula."""

from verify_degree_ten_binary_width_8192 import gram_determinants


def fibonacci(n):
    current, following = 0, 1
    for _ in range(n):
        current, following = following, current + following
    return current


def main():
    exponent = 61
    prime = 2**exponent - 1
    lucas_lehmer = 4
    for _ in range(exponent - 2):
        lucas_lehmer = (lucas_lehmer**2 - 2) % prime
    assert lucas_lehmer == 0
    root = (1 + pow(5, (prime + 1) // 4, prime)) * pow(2, -1, prime) % prime
    assert (root**2 - root - 1) % prime == 0

    widths = (30, 60, 61)
    gram = gram_determinants((-1, -1, 1), {n - 2 for n in widths})
    for n in widths:
        # beta < 13/8. This integer test implies the strict separation of lattices.
        assert prime * 8**n > 96 * 13**n
        expected = fibonacci(n) ** 2 - n % 2
        assert gram[n - 2] == expected
        print(f"n={n}, exp(2J)={16 * expected}")


if __name__ == "__main__":
    main()
