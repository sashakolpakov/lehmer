"""Certify the minimum prime prefix ratio using integer interval arithmetic."""

from itertools import compress
from math import isqrt


SCALE = 1 << 80
LOG_TERMS = 30
PREFIX_LIMIT = 100_000
SIEVE_LIMIT = 1 << 26
WINNER = 4_373
SEPARATOR_NUM = 560_521_915
SEPARATOR_DEN = 1_000_000_000


def ceildiv(a, b):
    return (a + b - 1) // b


def log_small(num, den):
    """Enclose SCALE * log(num/den) for 1 <= num/den <= 2."""
    assert den <= num <= 2 * den
    u, v = num - den, num + den
    term_num, term_den = 2 * SCALE * u, v
    lower = 0
    for j in range(LOG_TERMS):
        lower += term_num // ((2 * j + 1) * term_den)
        term_num *= u * u
        term_den *= v * v
    # w=u/v <= 1/3.  The unscaled remaining sum is <= (9/4)3^(-61).
    return lower, lower + LOG_TERMS + 1


LOG_TWO = log_small(2, 1)


def log_integer(x):
    exponent = x.bit_length() - 1
    lower, upper = log_small(x, 1 << exponent)
    return lower + exponent * LOG_TWO[0], upper + exponent * LOG_TWO[1]


def primes_through(limit):
    odds = bytearray(b"\x01") * ((limit + 1) // 2)
    odds[0] = 0
    for p in range(3, isqrt(limit) + 1, 2):
        if odds[p // 2]:
            start = p * p // 2
            odds[start::p] = bytes(len(range(start, len(odds), p)))
    yield 2
    yield from compress(range(1, limit + 1, 2), odds)


def verify_tail():
    assert 9 * SCALE < 4 * 3 ** (2 * LOG_TERMS + 1)
    harmonic_upper = sum(ceildiv(SCALE, j) for j in range(1, 100_001))
    gamma_upper = harmonic_upper - log_integer(100_000)[0]
    assert gamma_upper < log_small(17_811, 10_000)[0]
    assert 26 * LOG_TWO[0] > 18 * SCALE
    # Theorem 8, (3.29), then bounds A(p) / log(p) by (17811/10000)(649/648).
    assert 10_000 * 648 * SEPARATOR_DEN > 17_811 * 649 * SEPARATOR_NUM


def check_increment_block(left, product_upper):
    # log(p)/A(p-) >= log(left)/A(right) throughout this entire block.
    assert log_integer(left)[0] * SEPARATOR_DEN > SEPARATOR_NUM * product_upper


def main():
    verify_tail()
    product_lo = product_hi = SCALE
    sum_lo = sum_hi = 0
    left = PREFIX_LIMIT + 1
    right = left + left // 1000
    prefixes = blocks = count = wins = 0
    for p in primes_through(SIEVE_LIMIT):
        count += 1
        if p <= PREFIX_LIMIT:
            prefixes += 1
            lo, hi = log_integer(p)
            sum_lo += lo // (p - 1)
            sum_hi += ceildiv(hi, p - 1)
            product_lo = product_lo * p // (p - 1)
            product_hi = ceildiv(product_hi * p, p - 1)
            if p == WINNER:
                wins += 1
                assert sum_hi * SEPARATOR_DEN < SEPARATOR_NUM * (product_lo - SCALE)
                low_decimal = 5_605_219_101_182
                assert low_decimal * (product_hi - SCALE) < sum_lo * 10**13
                assert sum_hi * 10**13 < (low_decimal + 1) * (product_lo - SCALE)
            else:
                assert sum_lo * SEPARATOR_DEN > SEPARATOR_NUM * (product_hi - SCALE)
        else:
            if p > right:
                check_increment_block(left, product_hi)
                blocks += 1
                left = p
                right = left + left // 1000
            product_hi = ceildiv(product_hi * p, p - 1)
    check_increment_block(left, product_hi)
    blocks += 1
    assert wins == 1
    print(f"Checked {prefixes} individual prefixes and {blocks} increment blocks.")
    print(f"The sieve included {count} primes through {SIEVE_LIMIT}.")
    print("Unique minimizer 4373, with 0.5605219101182 < ratio < 0.5605219101183.")


if __name__ == "__main__":
    main()
