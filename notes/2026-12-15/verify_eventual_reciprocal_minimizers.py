"""Certify reciprocal minimizers from width 236. Pass the compiled census as argument."""

import argparse
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-11"))
from verify_low_degree_binary_support import graeffe

THETA_LOWER = F(25066, 10000)
THETA_HIGH_DEGREE = F(14332, 10000)
THETA_LOW_DEGREE = F(13865, 10000)


def exp_partial(t):
    return sum(t**j / factorial(j) for j in range(13))


def theta_upper(t):
    b = 1 / exp_partial(t)
    return 1 + 2*sum(b**(j*j) for j in range(1, 5)) + 2*b**25/(1-b**11)


def check_gaussian_bounds():
    t = F(1, 2)
    b = 1 / (exp_partial(t) + t**13 / factorial(13) / (1 - t/14))
    assert 1 + 2*sum(b**(j*j) for j in range(1, 6)) > THETA_LOWER
    plastic_lower = F(13247, 10000)
    assert plastic_lower**3 - plastic_lower - 1 < 0
    assert theta_upper(plastic_lower**4/2) < THETA_HIGH_DEGREE
    assert theta_upper(F(337, 250)**4/2) < THETA_LOW_DEGREE
    plastic_236 = 1_506_916_223_522_013_492_101_502_509_662
    assert THETA_LOWER**236 / THETA_HIGH_DEGREE**216 > plastic_236**2
    assert (THETA_LOWER / THETA_LOW_DEGREE)**236 > plastic_236**2
    assert THETA_LOWER / THETA_HIGH_DEGREE > F(5, 4)**2
    assert THETA_LOW_DEGREE < THETA_HIGH_DEGREE
    high = F(117629, 100000)
    assert high*(1+1/(236+F(7, 10)))**8 < F(5, 4)
    u, v = F(12806, 10000), F(1281, 1000)
    octic = lambda x: x**8 - x**5 - x**4 - x**3 + 1
    assert octic(u) < 0 < octic(v)
    assert 1_063_306_041 * (u**(236-38)-1) / v > plastic_236


def exceeds_cutoff(poly):
    """Use the two lower bounds on the Mahler measures of the root powers."""
    d = len(poly) - 1
    for j in range(9):
        k = 2**j
        cap = F(337, 250)**k
        if 2*max(map(abs, poly)) - sum(map(abs, poly)) > cap:
            return True
        if any(abs(a) > comb(d, i)*cap for i, a in enumerate(poly)):
            return True
        poly = graeffe(poly)
    return False


def octic_slice():
    """Compute the cyclic 38-step bitset in chunks, keeping two copies."""
    base = 15
    modulus = base**8 - base**5 - base**4 - base**3 + 1
    assert modulus == 2_562_077_251
    width = 1 << 18
    size = (modulus + width - 1) // width
    mask = (1 << width) - 1
    final_mask = (1 << (modulus - (size-1)*width)) - 1
    bits = [1] + [0]*size  # The final zero chunk pads reads at the boundary.
    step = 1
    for _ in range(38):
        following = [0]*(size+1)
        offset = modulus - step
        for i in range(size):
            j, skip = divmod(offset, width)
            shifted = bits[j] >> skip
            if skip:
                shifted |= bits[j+1] << (width-skip)
            if modulus-offset < width:
                shifted |= bits[0] << (modulus-offset)
            following[i] = (bits[i] | shifted) & mask
            offset += width
            if offset >= modulus:
                offset -= modulus
        following[-2] &= final_mask
        bits = following
        step = (step*base) % modulus
    return sum(chunk.bit_count() for chunk in bits)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("enumerator", type=Path)
    args = parser.parse_args()
    check_gaussian_bounds()
    rows = subprocess.run([args.enumerator.resolve()], check=True, capture_output=True,
                          text=True).stdout.splitlines()
    candidates = [tuple(map(int, row.split())) for row in rows]
    assert len(set(candidates)) == len(candidates) == 216
    survivors = {a for a in candidates if not exceeds_cutoff(a)}
    assert survivors == {(1,-1,0,1), (1,0,0,0,-1,0,-1),
                         (1,0,-1,0,0,0,1), (1,0,0,-1,0,0,0,0,0,1),
                         (1,0,0,-1,-1,-1,0,0,1)}
    print("Every minimizer is reciprocal with measure below 1.3247 from width 236.")
    assert octic_slice() == 1_063_306_041
    print("Every minimizing degree is even and at least ten from width 236.")


if __name__ == "__main__":
    main()
