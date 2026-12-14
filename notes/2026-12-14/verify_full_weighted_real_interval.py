"""Check the full-mask bound on every real radix from 1.546 to 1.568."""

from fractions import Fraction
from math import ceil


ODDS_NUMERATOR = 501
DENOMINATOR = 1000
SCALE = 2**24
MESHES = [
    1024, 512, 256, 256, 256, 256, 256, 256, 512, 512, 512,
    256, 512, 256, 512, 512, 1024, 512, 1024, 512, 1024, 1024,
]


def feasible_pair(source, skipped, chosen, mesh, lower, upper):
    """Eliminate x by comparing each lower endpoint to every upper one."""
    bottoms = [(source, 0), (0, skipped)]
    tops = [(source + 1, 0), (0, skipped + 1)]
    if chosen is not None:
        bottoms.append((mesh, chosen))
        tops.append((mesh, chosen + 1))
    for a, b in bottoms:
        for c, d in tops:
            if a < c:
                lower = max(lower, Fraction(b - d, c - a))
            elif a > c:
                upper = min(upper, Fraction(d - b, a - c))
            elif b >= d:
                return False
    return lower < upper


def constraints(cell, mesh):
    lower = Fraction(cell, DENOMINATOR)
    upper = Fraction(cell + 1, DENOMINATOR)
    outside = ceil(mesh * lower / (lower - 1))

    def successor_bins(index):
        return range(int(index * lower), ceil((index + 1) * upper))

    rows = []
    for source in range(outside):
        pairs = set()
        chosen_bins = successor_bins(source - mesh) if source >= mesh else [None]
        for skipped in successor_bins(source):
            for chosen in chosen_bins:
                if feasible_pair(source, skipped, chosen, mesh, lower, upper):
                    chosen_bin = outside if chosen is None else min(outside, chosen)
                    pairs.add((min(outside, skipped), chosen_bin))
        assert pairs
        rows.append(sorted(pairs))
    return rows


def check_cell(cell, mesh):
    rows = constraints(cell, mesh)
    outside = len(rows)
    weights = [SCALE] + [0] * outside
    for iteration in range(1, 1501):
        updated = weights.copy()
        for source, pairs in enumerate(rows):
            for skipped, chosen in pairs:
                rounded = (ODDS_NUMERATOR * weights[chosen] + DENOMINATOR - 1) // DENOMINATOR
                updated[source] = max(updated[source], weights[skipped] + rounded)
        assert max(updated) <= SCALE
        if updated == weights:
            assert weights[0] == SCALE and weights[outside] == 0
            for source, pairs in enumerate(rows):
                for skipped, chosen in pairs:
                    assert DENOMINATOR * (weights[source] - weights[skipped]) >= ODDS_NUMERATOR * weights[chosen]
            return outside, sum(map(len, rows)), iteration
        weights = updated
    raise AssertionError(f"Cell {cell} failed to stabilize")


if __name__ == "__main__":
    totals = [check_cell(cell, mesh) for cell, mesh in enumerate(MESHES, start=1546)]
    bins = sum(result[0] for result in totals)
    inequalities = sum(result[1] for result in totals)
    iterations = max(result[2] for result in totals)
    assert (len(totals), bins, inequalities, iterations) == (22, 32887, 133513, 989)
    print(f"{len(totals)} cells, {bins} bins, {inequalities} inequalities, at most {iterations} iterations")
