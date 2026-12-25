"""Ordered root-selection DP and independent exact checks on rational inputs.

Each row represents one distinct location in angular order. The caller supplies
the floor of drift times the location (in turns), the positive costs d/|P'|
at that location, and the positive comparison value |P| or None for a point
where no comparison is allowed. Positions and roots need not be computed
numerically. The routines here operate on the ordered data for one drift.
"""

from fractions import Fraction
from itertools import combinations, product
from math import prod


def ordered_product(rows, drift, width):
    """Minimum product and path for a given drift and integer width.

    Each path entry lists the omitted cost indices and comparison multiplicity
    at that row. Return None if no choice attains the given drift and width.
    """
    events = []
    for offset, costs, value in rows:
        order = sorted(range(len(costs)), key=costs.__getitem__, reverse=True)
        tail = [1] * (len(order) + 1)
        for j in reversed(range(len(order))):
            tail[j] = tail[j + 1] * costs[order[j]]
        # The states immediately before and after a location differ by at
        # most width. Multiplicity cannot exceed len(order) + width there.
        powers = [1]
        if value is not None:
            for _ in range(len(order) + width):
                powers.append(powers[-1] * value)
        events.append((offset, order, tail, powers))

    best = None
    # The interval contains the initial and terminal corrected count zero.
    for lo in range(-width, 1):
        states = {0: (Fraction(1), None)}
        for offset, order, tail, powers in events:
            first = lo + offset
            last = first + width
            next_states = {}
            for before, (cost, path) in states.items():
                if not first <= before <= last:
                    continue
                for after in range(first, last + 1):
                    for removed, factor in enumerate(tail):
                        copies = before + removed - after
                        if not 0 <= copies < len(powers):
                            continue
                        candidate = cost * factor / powers[copies]
                        if after not in next_states or candidate < next_states[after][0]:
                            node = (path, removed, copies)
                            next_states[after] = (candidate, node)
            states = next_states
            if not states:
                break
        if drift not in states:
            continue
        cost, node = states[drift]
        if best is None or cost < best[0]:
            path = []
            for _, order, _, _ in reversed(events):
                node, removed, copies = node
                path.append((tuple(order[:removed]), copies))
            best = cost, tuple(reversed(path))
    return best


def check_path(rows, drift, path):
    """Recompute the product and both extrema without interval states."""
    balance = 0
    values = [0]
    total = Fraction(1)
    assert len(rows) == len(path)
    for (offset, costs, value), (omitted, copies) in zip(rows, path):
        assert len(set(omitted)) == len(omitted)
        assert all(0 <= j < len(costs) for j in omitted)
        assert copies >= 0 and (value is not None or copies == 0)
        values.append(balance - offset)
        balance += len(omitted) - copies
        values.append(balance - offset)
        total *= prod(x for i, x in enumerate(costs) if i not in omitted)
        if copies:
            total /= value**copies
    assert balance == drift
    return total, max(values) - min(values)


def compositions(total, slots):
    if slots == 0:
        if total == 0:
            yield ()
    elif slots == 1:
        yield (total,)
    else:
        for head in range(total + 1):
            for tail in compositions(total - head, slots - 1):
                yield (head,) + tail


def brute_force(rows, drift):
    """Enumerate all subsets, including arbitrary omissions within ties."""
    options = []
    candidates = []
    for location, (_, costs, value) in enumerate(rows):
        options.append([subset for size in range(len(costs) + 1)
                        for subset in combinations(range(len(costs)), size)])
        if value is not None:
            candidates.append(location)
    for omitted in product(*options):
        count = sum(map(len, omitted)) - drift
        if count < 0:
            continue
        for assignment in compositions(count, len(candidates)):
            multiplicity = dict(zip(candidates, assignment))
            path = [(subset, multiplicity.get(i, 0)) for i, subset in enumerate(omitted)]
            yield check_path(rows, drift, path)


def verify():
    cases = 0
    paths = 0
    turns = [Fraction(0), Fraction(2, 7), Fraction(5, 6)]
    prices = (Fraction(4, 3), Fraction(1, 7), Fraction(5, 2))
    for sizes in product(range(3), repeat=3):
        if not 1 <= sum(sizes) <= 4:
            continue
        for mask in range(8):
            for drift in range(-3, sum(sizes) + 1):
                rows = [
                    (int(drift * t // 1),
                     tuple(prices[(i + j) % 3] for j in range(sizes[i])),
                     prices[(i + 1) % 3] if mask & (1 << i) else None)
                    for i, t in enumerate(turns)
                ]
                choices = list(brute_force(rows, drift))
                paths += len(choices)
                for width in range(5):
                    expected = min((cost for cost, span in choices if span <= width),
                                   default=None)
                    actual = ordered_product(rows, drift, width)
                    assert (actual is None) == (expected is None)
                    if actual is not None:
                        cost, path = actual
                        recomputed, span = check_path(rows, drift, path)
                        assert cost == recomputed == expected and span <= width
                    cases += 1
    print(f"{cases} ordered comparisons passed against {paths} exact paths")


if __name__ == "__main__":
    verify()
