# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Check the cap-64 degree and signature comparisons. Optionally pass the pinned minima file."""

import argparse
import sys
from math import comb
from pathlib import Path

from flint import arb

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "2026-12-14"))
from verify_mixed_signature_octic_minimum import grid_log_volume, height, majorants
from verify_stable_degree_binary_cutoff import MINIMA, catalogue, squared_roots


def compare_measure(half, target_degree, below):
    """Compare M^64 with 2^(64-target_degree) using integer Graeffe transforms."""
    p = list(half) + list(half[-2::-1])
    degree = len(p) - 1
    binomials = [comb(degree, j)**64 for j in range(degree + 1)]
    for step in range(17):
        exponent = (64 - target_degree) * 2**step
        if below:
            if sum(map(abs, p))**64 < 1 << exponent:
                return
        elif any(abs(a)**64 > b << exponent for a, b in zip(p, binomials)):
            return
        if step < 16:
            p = squared_roots(p)
    raise ValueError(f"Missing measure certificate at degrees {degree}, {target_degree}")


def real_resultant_bound(d, b, n, power):
    h = arb(2).log() * (64 - d) / 64
    total = power * (n * (n*n - 1) // 6) * h + (d - 2*b) * n * arb(n).log() / 2
    return total + 2*b*sum(
        (n - j) * (-(-power*j*h/b).expm1()).log() for j in range(1, n)
    )


def signature_bound(d, b, c, profile):
    h = arb(2).log() * (64 - d) / 64
    q = d // 2
    delta = max(arb("14.39").log(), arb("2.93") + arb("0.865")*(q-2*c)/q - arb("15.08")/q)
    n = d * sum(profile.values())
    u = sum(j*m for j, m in profile.items())
    s = b + 2*c
    gain = arb(0)
    for j, m in profile.items():
        gram = grid_log_volume(n, m)
        radial = gram + m*m*(-(-2*j*h).expm1()).log()
        pair = 2*gram - grid_log_volume(n, 2*m) - 2*m*m*(2*(j*h/s).sinh()).log()
        gain += max(arb(0), radial, s*pair/2)
    return height(majorants(profile), d, delta) + gain/(n*u)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--minima", type=Path, help="local checksum-pinned BestByDegree_200.txt")
    minima = dict(catalogue(MINIMA, parser.parse_args().minima))
    assert all(d in minima for d in range(8, 55, 2))
    witness = {44: 1, 37: 1, 29: -1, 22: -1, 15: -1, 7: 1, 0: 1}
    assert minima[44] == tuple(witness.get(j, 0) for j in range(44, 21, -1))
    compare_measure(minima[44], 44, below=True)
    for d in range(46, 55, 2):
        for e in range(8, d + 1, 2):
            if d % e == 0:
                compare_measure(minima[e], d, below=False)
    for e in range(8, 33, 2):
        compare_measure(minima[e], 56, below=False)
    assert 21**64 > (20**64 << 4)
    assert 13**64 > (10**64 << 19)

    assert real_resultant_bound(56, 4, 30, 2) < -1371
    assert real_resultant_bound(58, 3, 30, 2) < -212
    assert real_resultant_bound(56, 3, 61, 1) < -2900

    profiles = ({1: 1}, {1: 18, 5: 1, 7: 2, 11: 2, 13: 2, 17: 1, 19: 1},
                {1: 24, 5: 1, 7: 2, 11: 2, 13: 2, 17: 1, 19: 1})
    for d, ceilings in ((56, (10, 10, 9, 8)), (58, (8, 7, 6))):
        h = arb(2).log() * (64-d)/64
        for b, ceiling in enumerate(ceilings):
            for c in range(ceiling + 1, (d//2-b)//2 + 1):
                assert any(signature_bound(d, b, c, p) > h for p in profiles), (d, b, c)
        print(f"Degree {d}: maximum allowed c by ascending real-pair count: {ceilings}.")
    print("Degree 44 occurs. All degrees above 44 except 56 and 58 are excluded.")


if __name__ == "__main__":
    main()
