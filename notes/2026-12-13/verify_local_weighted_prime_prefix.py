# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint>=0.8"]
# ///
"""Count every multiplier of order at least ceil(log2 p) by its dyadic mask size.

Run with `uv run verify_local_weighted_prime_prefix.py 127 --width 7`, or
use Python with python-flint installed. The default width is floor(log2 n),
n = ceil(log2 p). Larger widths are allowed and cost exponentially more.
The polynomial census neither scans F_p nor factors p - 1. For small primes,
--cross-check also runs an independent exhaustive calculation. To classify
all nontorsion algebraic roots at a given width, use --native --width 6.
"""

import argparse
from collections import Counter
from itertools import combinations, product

from flint import fmpz, fmpz_mod_poly_ctx, fmpz_poly


def small_orders(prime, cutoff):
    """List the possible ineligible orders and count their elements exactly."""
    totient = list(range(cutoff))
    for q in range(2, cutoff):
        if totient[q] == q:
            for multiple in range(q, cutoff, q):
                totient[multiple] -= totient[multiple] // q
    orders = [j for j in range(1, cutoff) if (prime - 1) % j == 0]
    return orders, sum(totient[j] for j in orders)


def signed_relations(ring, width):
    """Normalize the least exponent to zero and its coefficient to +1."""
    for degree in range(1, width):
        for middle in product((-1, 0, 1), repeat=degree - 1):
            for leading in (-1, 1):
                yield ring([1, *middle, leading])


def add_root_set(classes, new_roots):
    """Refine disjoint root classes with one monic, squarefree root polynomial."""
    refined = []
    for index, old in enumerate(classes):
        shared = old.gcd(new_roots)
        if shared.is_one():
            refined.append(old)
            continue
        refined.append(shared)
        if shared != old:
            refined.append(old // shared)
        new_roots = new_roots // shared
        if new_roots.is_one():
            refined.extend(classes[index + 1 :])
            return refined
    refined.append(new_roots)
    return refined


def exceptional_classes(prime, width, orders, ring):
    """Partition eligible roots by exactly which signed words vanish on them."""
    x = ring.gen()
    classes = []
    seen = set()
    for word in signed_relations(ring, width):
        # X^p - X has all elements of F_p as simple roots. Work modulo word.
        roots = word.gcd(x.pow_mod(prime, word) - x)
        if roots.is_one() or roots in seen:
            continue
        seen.add(roots)
        for order in orders:
            roots = roots // roots.gcd(x.pow_mod(order, roots) - 1)
            if roots.is_one():
                break
        if not roots.is_one():
            classes = add_root_set(classes, roots)
    return classes


def endpoint_ids(width, roots, ring):
    """A residue modulo the class polynomial identifies a binary endpoint."""
    x = ring([0, 1])
    power = ring([1]) % roots
    residues = [ring([])]
    for _ in range(width):
        residues += [r + power for r in residues]
        power = (power * x) % roots
    labels = {}
    return [labels.setdefault(tuple(map(int, r)), len(labels)) for r in residues]


def largest_mask(width, endpoints):
    """Compute D_a(x,2) exactly, excluding the empty subset at every mask."""
    scale = 1 << width
    weights = [1 << (width - bits.bit_count()) for bits in range(scale)]
    for size in range(width, -1, -1):
        for positions in combinations(range(width), size):
            mask = sum(1 << i for i in positions)
            totals = {}
            subset = mask
            while subset:
                y = endpoints[subset]
                total = totals.get(y, 0) + weights[subset]
                if total > scale:
                    break
                totals[y] = total
                subset = (subset - 1) & mask
            else:
                return size


def census(prime, width=None):
    if prime < 2 or not fmpz(prime).is_prime():
        raise ValueError("p must be prime")
    cutoff = (prime - 1).bit_length()
    if width is None:
        width = cutoff.bit_length() - 1
    if width < 0:
        raise ValueError("width must be nonnegative")
    orders, ineligible = small_orders(prime, cutoff)
    ring = fmpz_mod_poly_ctx(prime)
    classes = exceptional_classes(prime, width, orders, ring)
    eligible = prime - 1 - ineligible
    generic = eligible - sum(poly.degree() for poly in classes)
    counts = Counter()
    if generic:
        counts[width] = generic
    for poly in classes:
        # Every point in this class has the same endpoint equality partition.
        # Its polynomial splits into degree(poly) distinct linear factors.
        counts[largest_mask(width, endpoint_ids(width, poly, ring))] += poly.degree()
    if generic < 0 or sum(counts.values()) != eligible:
        raise ArithmeticError("root classes have inconsistent total degree")
    return cutoff, width, generic, counts



def native_census(width):
    """Count distinct colliding nontorsion roots over Q by dyadic mask size."""
    if width < 0:
        raise ValueError("width must be nonnegative")
    degree = max(0, width - 1)
    torsion = fmpz_poly([1])
    # phi(j)^2 >= j/2, so a cyclotomic factor of degree <= d has order <= 2d^2.
    for order in range(1, 2 * degree**2 + 1):
        cyclotomic = fmpz_poly.cyclotomic(order)
        if cyclotomic.degree() <= degree:
            torsion *= cyclotomic
    classes = []
    for word in signed_relations(fmpz_poly, width):
        if word.leading_coefficient() < 0:
            word = -word
        roots = word // word.gcd(word.derivative())
        roots = roots // roots.gcd(torsion)
        if not roots.is_one():
            classes = add_root_set(classes, roots)
    counts = Counter()
    failures = []
    for roots in classes:
        size = largest_mask(width, endpoint_ids(width, roots, fmpz_poly))
        counts[size] += roots.degree()
        if size < width:
            failures.append((size, roots))
    return counts, failures


def exhaustive_census(prime, width, cutoff):
    """Independent check for small examples, using direct integer convolution."""
    counts = Counter()
    generic = 0
    for x in range(1, prime):
        if any(pow(x, j, prime) == 1 for j in range(1, cutoff)):
            continue
        powers = [pow(x, j, prime) for j in range(width)]
        for size in range(width, -1, -1):
            for chosen in combinations(powers, size):
                masses = {0: 1}
                for power in chosen:
                    updated = Counter()
                    for y, mass in masses.items():
                        updated[y] += 2 * mass
                        updated[(y + power) % prime] += mass
                    masses = updated
                if size == width and len(masses) == 1 << width:
                    generic += 1
                masses[0] -= 1 << size  # Omit the empty word.
                if max(masses.values()) <= 1 << size:
                    break
            else:
                continue
            counts[size] += 1
            break
    return generic, counts


def show_native(width):
    counts, failures = native_census(width)
    print(f"width={width}  colliding nontorsion algebraic roots={sum(counts.values())}")
    print("D_a(x,2)  colliding roots")
    for size, count in sorted(counts.items()):
        print(f"{size:8}  {count}")
    print(f"Every other nontorsion number has D_a(x,2)={width}.")
    print("Classes below full width (a polynomial may be reducible):")
    for size, poly in failures:
        print(f"D={size}  {poly}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("p", type=int, nargs="?", help="prime modulus")
    parser.add_argument("--native", action="store_true",
                        help="classify colliding nontorsion algebraic roots instead")
    parser.add_argument("--width", type=int, help="prefix width (default: floor(log2 n))")
    parser.add_argument("--cross-check", action="store_true",
                        help="also scan the field and verify by independent exact convolution")
    args = parser.parse_args()
    if args.native:
        if args.p is not None or args.width is None or args.cross_check:
            parser.error("--native requires --width and takes neither p nor --cross-check")
        if args.width < 0:
            parser.error("width must be nonnegative")
        show_native(args.width)
        return
    if args.p is None:
        parser.error("supply a prime p or use --native --width")
    try:
        cutoff, width, generic, counts = census(args.p, args.width)
    except ValueError as error:
        parser.error(str(error))
    print(f"p={args.p}  order cutoff={cutoff}  width={width}")
    print(f"eligible multipliers={sum(counts.values())}  collision-free multipliers={generic}")
    print("D_a(x,2)  multipliers")
    for size, count in sorted(counts.items()):
        print(f"{size:8}  {count}")
    if args.cross_check:
        if exhaustive_census(args.p, width, cutoff) != (generic, counts):
            raise ArithmeticError("polynomial census disagrees with direct field census")
        print("Direct field census agrees.")


if __name__ == "__main__":
    main()
