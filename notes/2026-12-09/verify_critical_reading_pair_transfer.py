"""Verify the finite integer certificate for the twelfth-erasure joint count."""

from collections import deque


def transitions(k, background=0, full_states=False):
    empty = (k, k + 1)
    rows = {}
    initial = ([(a, b) for a in range(1, k + 1) for b in range(1, k + 2)]
               if full_states else [empty])
    queue = deque(initial)
    reached = set(initial)
    while queue:
        a, b = state = queue.popleft()
        successors = []
        for s in (0, 1):
            for c in (0, 1):
                if (s and a < k) or (c and b < k):
                    continue
                if background + s - c + int(b in (1, k)) not in (0, 1):
                    continue
                target = (
                    1 if s else min(a + 1, k),
                    1 if c else min(b + 1, k + 1),
                )
                successors.append(target)
                if target not in reached:
                    reached.add(target)
                    queue.append(target)
        rows[state] = successors
    return rows


def extend(rows, counts):
    return {state: sum(counts[t] for t in row) for state, row in rows.items()}


def main():
    k = 12
    rows = transitions(k)
    assert len(rows) == 145
    counts = dict.fromkeys(rows, 1)
    for _ in range(500):
        counts = extend(rows, counts)
    next_counts = extend(rows, counts)
    scale = 10**12
    lower = min(scale * next_counts[t] // counts[t] for t in rows)
    upper = max(-(-scale * next_counts[t] // counts[t]) for t in rows)
    assert (lower, upper) == (1238271848464, 1238271848465)
    print(f"{len(rows)} states; lower and upper numerators {lower}, {upper}")

    period = (1, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0)
    kernels = [transitions(k, bit, full_states=True) for bit in (0, 1)]

    def advance_period(f):
        for bit in reversed(period):
            f = extend(kernels[bit], f)
        return f

    counts = dict.fromkeys(kernels[0], 1)
    for _ in range(60):
        counts = advance_period(counts)
    next_counts = advance_period(counts)
    assert counts[k, k + 1] > 0
    assert all(not next_counts[t] for t in counts if not counts[t])
    live = [t for t in counts if counts[t]]
    lower = min(scale * next_counts[t] // counts[t] for t in live)
    upper = max(-(-scale * next_counts[t] // counts[t]) for t in live)
    assert (len(live), lower, upper) == (144, 14444112421452, 14444112421453)
    assert lower**20 > (2**77) * scale**20
    print(f"Period of {len(period)}; lower and upper numerators {lower}, {upper}")


if __name__ == "__main__":
    main()
