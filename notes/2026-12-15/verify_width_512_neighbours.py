# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Exhaust radius-two changes to the pinned degree-56--102 catalogue half-vectors.

Run with uv run --script verify_width_512_neighbours.py [catalogue] [--audit].
Requires a C++17 compiler. Only the reference catalogue is downloaded.
"""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations, product
from math import gcd
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flint import arb, ctx, fmpz_poly

from verify_centered_cyclotomic_graeffe_candidates import graeffe, power_separation_rank
from verify_weighted_graeffe_minima import LEHMER, score
from verify_stable_degree_binary_cutoff import SMALL, catalogue

WIDTH = 512
TARGET = score(LEHMER, WIDTH)
SOURCE = Path(__file__).with_name("sieve_reciprocal_neighbours.cpp")


def make_header(upper):
    ctx.prec = 100
    cosines = []
    for k in range(2*WIDTH):
        sample = (arb(k)/WIDTH).cos_pi() * 2**41
        nearest = round(float(sample))
        assert abs(sample-nearest) < 1
        cosines.append(nearest)
    fractions = [(v**16).bit_length()-1-112 for v in range(128, 256)]
    lines = [cosines, fractions, [(upper**16).bit_length()-1]]
    return "".join(" ".join(map(str, line))+"\n" for line in lines)


def run_sieve(exe, header, rows):
    inputs = "".join(" ".join(map(str, (d, *h)))+"\n" for d, h in rows)
    run = subprocess.run([exe], input=header+inputs, capture_output=True,
                         text=True, check=True)
    visits, linear, resultant, pending = map(int, run.stderr.split())
    survivors = Counter(tuple(map(int, line.split())) for line in run.stdout.splitlines())
    assert visits == sum(1+2*(d//2)*(d//2+1) for d, _ in rows)
    assert pending == sum(survivors.values())
    assert visits == linear+resultant+pending
    return Counter(visits=visits, linear=linear, resultant=resultant), survivors


def graeffe_score(p):
    d = p.degree()
    for _ in range(9):
        p = graeffe(p)
    return int(sum(abs(c) for c in p)) << d


def full(half):
    return fmpz_poly(list(half + half[-2::-1]))


def mutations(seed):
    yield seed
    for j in range(1, len(seed)):
        for delta in (-2, -1, 1, 2):
            a = list(seed)
            a[j] += delta
            yield tuple(a)
    for i, j in combinations(range(1, len(seed)), 2):
        for u, v in product((-1, 1), repeat=2):
            a = list(seed)
            a[i] += u
            a[j] += v
            yield tuple(a)


def check_audit(exe, header, rows, upper):
    for d in (56, 78, 102):
        seed = next(h for deg, h in rows if deg == d)
        _, remaining = run_sieve(exe, header, [(d, seed)])
        for h in mutations(seed):
            if h not in remaining:
                p = full(h)
                assert p(1) == 0 or p(-1) == 0 or graeffe_score(p) > upper
    print("Audit passed at degrees 56, 78, 102", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalogue", type=Path, nargs="?")
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    rows = [(d, h) for d, h in catalogue(SMALL, args.catalogue) if 56 <= d <= 102]
    assert len(rows) == 2036
    assert TARGET == 25153118460299486779910222583251224179712
    assert graeffe_score(fmpz_poly(list(LEHMER))) == TARGET
    upper = min(graeffe_score(full(h)) for _, h in rows)
    header = make_header(upper)
    with TemporaryDirectory() as directory:
        exe = Path(directory)/"sieve"
        subprocess.run(["c++", "-std=c++17", "-O3", str(SOURCE), "-o", str(exe)], check=True)
        if args.audit:
            check_audit(exe, header, rows, upper)
        with ThreadPoolExecutor(args.jobs) as pool:
            shards = [pool.submit(run_sieve, exe, header, rows[i::args.jobs])
                      for i in range(args.jobs)]
            counts, survivors = Counter(), Counter()
            for shard in shards:
                part, pending = shard.result()
                counts.update(part)
                survivors.update(pending)
    counts["pending"] = sum(survivors.values())
    finalists = []
    for h, multiplicity in survivors.items():
        value = graeffe_score(full(h))
        if value <= upper:
            finalists.append((value, h, multiplicity))
    print(f"{len(survivors)} distinct half-vectors reached the direct score check")
    print(f"{len(finalists)} distinct half-vectors at or below the trial score")
    minima = {}
    for value, h, _ in sorted(finalists):
        if "exponent gcd one" in minima and value > minima["exponent gcd one"][0]:
            break
        p = full(h)
        if p.is_cyclotomic() or p.factor()[1] != [(p, 1)]:
            continue
        minima.setdefault("all irreducible nontorsion", (value, h))
        if gcd(*(i for i, coefficient in enumerate(p) if coefficient)) == 1:
            minima.setdefault("exponent gcd one", (value, h))
    for name, count in counts.items():
        print(f"{name}: {count}")
    for group, (value, h) in minima.items():
        print(group, "minimum", value, "degree", 2*(len(h)-1), "half-coefficients", h)
    assert counts == {"visits": 6940000, "linear": 108499,
                      "resultant": 6821115, "pending": 10386}
    assert (len(survivors), len(finalists)) == (3590, 1966)
    assert minima["exponent gcd one"][0] == 4180276751892037964439556626964876117960930785185107084994704048128
    assert minima["all irreducible nontorsion"][0] == 3018797214295253649396301145469136232029681750110551345339564032
    assert minima["all irreducible nontorsion"][0] > TARGET
    p = full(minima["exponent gcd one"][1])
    rank = power_separation_rank(p)
    assert rank == p.degree()
    print("Power-separation rank of the primitive minimizer", rank)



if __name__ == "__main__":
    main()
