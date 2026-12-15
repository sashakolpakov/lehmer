# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Certify the dyadic Graeffe minima through 256 and the degree-below-20 comparisons."""

import argparse
import sys
from itertools import product
from math import comb
from pathlib import Path

from flint import arb, fmpz_poly

NOTES = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(NOTES / "2026-12-14"))
sys.path.insert(0, str(NOTES / "2026-12-11"))
from verify_low_degree_binary_support import graeffe
from verify_mixed_signature_octic_minimum import lower_bound
from verify_stable_degree_binary_cutoff import SMALL, catalogue

# Coefficients are listed in descending order.
GOLDEN = (1, -1, -1)
PLASTIC = (1, 0, -1, -1)
LEHMER = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
EXPECTED = {
    1: (12, GOLDEN), 2: (20, GOLDEN), 4: (36, GOLDEN),
    8: (136, PLASTIC), 16: (776, PLASTIC), 32: (65976, PLASTIC),
    64: (278459392, LEHMER), 128: (39996213953536, LEHMER),
    256: (6444032952313623512064, LEHMER),
}


def score(poly, width):
    degree = len(poly)-1
    for _ in range(width.bit_length()-1):
        poly = graeffe(poly)
    return (2**degree)*sum(map(abs, poly))


def representative(poly):
    reflections = (poly, tuple(a*(-1)**i for i, a in enumerate(poly)))
    inverses = [tuple(p[-1]*a for a in reversed(p)) for p in reflections]
    return min(*reflections, *inverses)


def small_coefficient_box(d, width, best):
    assert d <= 4
    box = []
    for j in range(1, d):
        binomial = comb(d, j)
        bound = binomial
        while (2**d)*(bound+1)**width <= best*(binomial**width):
            bound += 1
        box.append(range(-bound, bound+1))
    for middle in product(*box):
        for constant in (-1, 1):
            poly = (1, *middle, constant)
            p = fmpz_poly(list(reversed(poly)))
            if not p.is_cyclotomic() and p.factor()[1] == [(p, 1)]:
                yield poly


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", nargs="?", type=Path,
                        help="optional SHA-256-pinned AllSmallMeasures_200.txt")
    rows = {d: [] for d in range(2, 20)}
    for d, half in catalogue(SMALL, parser.parse_args().catalogue):
        if d < 20:
            rows[d].append(half+half[-2::-1])

    # Extend the established 56--64 bound to the next even stable degree.
    h = (arb(21)/20).log()
    worst = min(lower_bound(66, c, h) for c in range(17))
    assert worst > arb('0.0489') > h
    print(f"Degree 66 mixed-signature lower bound at log(21/20): {worst}")

    for width, (target, expected_poly) in EXPECTED.items():
        initial = min(score(p, width) for p in (GOLDEN, PLASTIC, LEHMER))
        # Track equality as well as strict improvement on the benchmark.
        candidates = set()
        for d in range(2, initial.bit_length()+1):
            if 3*(2**d) > initial:
                break
            if d >= 56:
                assert width == 256 and d <= 70
                if d % 2:
                    assert initial*10**width < 2**d*13**width
                elif d <= 66:
                    assert initial*20**width < 2**d*21**width
                else:
                    assert arb(2)/arb(3*d).log()**3 > arb(1)/80
                    assert initial*80**width < 2**d*81**width
                continue
            if d >= 20:
                # A winner must improve on Lehmer's polynomial. The published
                # stable-degree catalogue through 55 excludes this interval.
                continue
            if initial*10**width < (2**d)*13**width:
                candidates.update(rows[d])
            else:
                candidates.update(small_coefficient_box(d, width, initial))
        values = {representative(p): score(p, width) for p in candidates}
        minimum = min(values.values())
        assert minimum == target
        assert {p for p, v in values.items() if v == minimum} == {representative(expected_poly)}
        print(width, minimum, len(expected_poly)-1)

    # A low-degree minimum at these widths lies in the complete M < 1.3 list.
    listed = [p for polys in rows.values() for p in polys]
    assert len(listed) == 61
    for width in (512, 1024, 2048):
        target = score(LEHMER, width)
        assert target*10**width < 13**width
        assert {representative(p) for p in listed if score(p, width) <= target} == {representative(LEHMER)}
    for poly in listed:
        if representative(poly) == representative(LEHMER):
            continue
        # L(P^[q]) <= 2^d M(P)^q, and score already contains the extra 2^d.
        assert any(score(poly, q)*50**q > (4**(len(poly)-1))*59**q
                   for q in (128, 256, 512, 1024, 2048, 4096, 8192))
    assert 11800**4096 > 2**18*11763**4096
    print('All dyadic widths from 64 have the Lehmer orbit as the unique minimum through degree 19.')


if __name__ == '__main__':
    main()
