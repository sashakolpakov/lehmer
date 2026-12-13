"""Certify one-site observables for the plastic number. Requires python-flint."""
from collections import Counter, deque
from itertools import product

from flint import acb_poly, arb, arb_mat, ctx, fmpq, fmpz_poly

from verify_plastic_reversal_collisions import apply, returning_graph


def logarithmic_perron_bracket(rows, denominator, iterations):
    vector = [1] * len(rows)
    for _ in range(iterations):
        vector = apply(rows, vector)
    successor = apply(rows, vector)
    low = high = 0
    for j in range(1, len(vector)):
        if successor[j] * vector[low] < successor[low] * vector[j]:
            low = j
        if successor[j] * vector[high] > successor[high] * vector[j]:
            high = j
    return tuple(arb(fmpq(successor[i], denominator * vector[i])).log()
                 for i in (low, high))


def tie_curvature():
    base = returning_graph(fmpz_poly([-1, -1, 0, 1]))
    assert len(base) == 179
    denominator = 10**9

    def bracket(d, k):
        rows = [[(j, w * (d + k if w == 2 else d)) for j, w in row] for row in base]
        return logarithmic_perron_bracket(rows, d, 440)

    origin, _ = bracket(1, 0)
    _, minus = bracket(denominator, -1)
    _, plus = bracket(denominator, 1)
    lo = (origin - minus) / (-(1 - arb(1) / denominator).log())
    hi = (plus - origin) / (1 + arb(1) / denominator).log()
    assert lo > arb('0.50010030383') and hi < arb('0.50010030409')
    assert -4/lo > arb('-7.998395461') and -4/hi < arb('-7.998395456')
    print(f'Tie frequency bracket: {lo}, {hi}.')
    print(f'Middle curvature bracket: {-4 / lo}, {-4 / hi}.')


def expanded_return_graph(max_digit=2):
    # For the plastic cubic the two other conjugates have modulus below one.
    theta = arb('1.324717957244746025960908854478097340734404056901734')
    radius = arb('1e-50')
    assert (theta - radius)**3 - (theta - radius) - 1 < 0
    assert (theta + radius)**3 - (theta + radius) - 1 > 0
    theta += arb(0, radius)
    zero = (0, 0, 0)
    indices = {zero: 0}
    queue = deque([zero])
    edges = []
    while queue:
        a, b, c = queue.popleft()
        row = []
        for digit in range(-max_digit, max_digit + 1):
            state = c + digit, a + c, b
            if state not in indices:
                if abs(state[0] + theta * (state[1] + theta * state[2])) > max_digit / (theta - 1):
                    continue
                indices[state] = len(indices)
                queue.append(state)
            row.append((indices[state], digit))
        edges.append(row)
    parents = [[] for _ in edges]
    for i, row in enumerate(edges):
        for j, _ in row:
            parents[j].append(i)
    live = {0}
    queue = deque([0])
    while queue:
        for i in parents[queue.popleft()]:
            if i not in live:
                live.add(i)
                queue.append(i)
    relabel = {i: j for j, i in enumerate(sorted(live))}
    return [[(relabel[j], digit) for j, digit in edges[i] if j in live] for i in sorted(live)]


def accessible(rows):
    result = {0}
    queue = [0]
    for i in queue:
        for j, _ in rows[i]:
            if j not in result:
                result.add(j)
                queue.append(j)
    return result


def right_eigenvector(rows, active, core, lam):
    pinned = sorted(core - {0})
    positions = {i: j for j, i in enumerate(pinned)}
    coefficient = arb_mat(len(pinned), len(pinned))
    forcing = arb_mat(len(pinned), 1)
    for i in pinned:
        k = positions[i]
        coefficient[k, k] = lam
        for j, w in rows[i]:
            if j == 0:
                forcing[k, 0] = forcing[k, 0] + w
            elif j in positions:
                coefficient[k, positions[j]] = coefficient[k, positions[j]] - w
    solution = coefficient.solve(forcing)
    values = {i: solution[k, 0] for i, k in positions.items()}
    values[0] = arb(1)
    pending = set()
    def visit(i):
        if i not in active:
            return arb(0)
        if i not in values:
            assert i not in pending, 'Unexpected ordinary nontrivial component'
            pending.add(i)
            diagonal = sum(w for j, w in rows[i] if i == j)
            assert lam > diagonal
            values[i] = sum(w * visit(j) for j, w in rows[i] if i != j) / (lam - diagonal)
            pending.remove(i)
        return values[i]
    return [visit(i) for i in range(len(rows))]


def finite_laplacian(expanded, rows):
    marked = [[(j, 2 if digit == 0 else -1) for j, digit in row if digit % 2 == 0]
              for row in expanded]
    ordinary = [1] + [0] * (len(rows) - 1)
    insertion = [0] * len(rows)
    counts = Counter({(0, 0, 0): 1})
    generators = []
    power = (1, 0, 0)
    for m in range(1, 14):
        generators.append(power)
        counts.update({tuple(y[i] + power[i] for i in range(3)): n
                       for y, n in list(counts.items())})
        a, b, c = power
        power = c, a + c, b
        insertion = [a + b for a, b in zip(apply(rows, insertion), apply(marked, ordinary))]
        ordinary = apply(rows, ordinary)
        collision = sum(v * v for v in counts.values())
        assert ordinary[0] == collision
        overlap = sum(v * counts[tuple(y[i] + g[i] for i in range(3))]
                      for g in generators for y, v in counts.items())
        assert insertion[0] == 2 * (m * collision - overlap)


def actual_laplacian():
    expanded = expanded_return_graph()
    rows = [[(j, 2 - int(bool(d))) for j, d in row if abs(d) <= 1] for row in expanded]
    finite_laplacian(expanded, rows)
    reverse = [[] for _ in rows]
    for i, row in enumerate(rows):
        for j, w in row:
            reverse[j].append((i, w))
    forward, backward = accessible(rows), accessible(reverse)
    core = forward & backward
    assert (len(expanded), len(forward), len(backward), len(core)) == (1489, 359, 743, 179)
    core_order = sorted(core)
    index = {i: k for k, i in enumerate(core_order)}
    restricted = [[(index[j], w) for j, w in rows[i] if j in core] for i in core_order]
    lower, upper = logarithmic_perron_bracket(restricted, 1, 500)
    lam = lower.union(upper).exp()
    right = right_eigenvector(rows, backward, core, lam)
    left = right_eigenvector(reverse, forward, core, lam)
    norm = sum(left[i] * right[i] for i in core)
    numerator = arb(0)
    for i in forward:
        for j, digit in expanded[i]:
            if j in backward and digit % 2 == 0:
                numerator += left[i] * right[j] * (2 if digit == 0 else -1)
    mean = numerator / (4 * lam * norm)
    assert arb('0.00001917457390897257291792604') < mean < arb('0.00001917457390897257291792606')
    print(f'Actual power-Cayley Laplacian expectation: {mean}.')
    return mean


def global_cycles():
    roots = acb_poly([-1, -1, 0, 1]).roots(tol=1e-25)
    bounds = [1 / abs(abs(z) - 1) for z in roots]
    coefficients = [lambda z: z * z - 1, lambda z: z, lambda z: 1]
    for numerator, upper in zip(coefficients, (9, 7, 8)):
        assert sum(t * abs(numerator(z) / (3*z*z - 1)) for t, z in zip(bounds, roots)) < upper
    states = list(product(range(-8, 9), range(-6, 7), range(-7, 8)))
    index = {state: i for i, state in enumerate(states)}
    rows = [[] for _ in states]
    reverse = [[] for _ in states]
    for i, (a, b, c) in enumerate(states):
        for d in (-1, 0, 1):
            target = c + d, a + c, b
            if target in index:
                j = index[target]
                rows[i].append((j, 1))
                reverse[j].append((i, 1))

    def closure(graph, start):
        seen = {start}
        todo = [start]
        for i in todo:
            for j, _ in graph[i]:
                if j not in seen:
                    seen.add(j)
                    todo.append(j)
        return seen
    zero = index[(0, 0, 0)]
    core = closure(rows, zero) & closure(reverse, zero)
    assert len(core) == 179
    # A cycle through the core and back would belong to the core. Kahn's
    # algorithm certifies that its complement has no nontrivial cycles.
    outside = set(range(len(states))) - core
    indegree = {i: sum(1 for j, _ in reverse[i] if i != j and j in outside) for i in outside}
    queue = [i for i, d in indegree.items() if d == 0]
    for i in queue:
        for j, _ in rows[i]:
            if j in outside and i != j:
                indegree[j] -= 1
                if indegree[j] == 0:
                    queue.append(j)
    assert len(queue) == len(outside)
    print(f'Global ordinary cycle box: {len(states)} states, primitive core size {len(core)}.')


def pinned_derivative(rows, core, lam, forcing):
    # Solve (lam I - A) w = forcing with normalization w[0] = 0.
    inside = sorted(core - {0})
    index = {i: j for j, i in enumerate(inside)}
    values = {0: arb(0)}
    pending = set()
    def visit(i):
        if i not in values:
            assert i not in core and i not in pending
            pending.add(i)
            total = forcing[i] + sum(w * visit(j) for j, w in rows[i] if i != j)
            diagonal = sum(w for j, w in rows[i] if i == j)
            values[i] = total / (lam - diagonal)
            pending.remove(i)
        return values[i]
    matrix = arb_mat(len(inside), len(inside))
    rhs = arb_mat(len(inside), 1)
    for i in inside:
        k = index[i]
        matrix[k, k] = lam
        rhs[k, 0] = forcing[i]
        for j, w in rows[i]:
            if j in index:
                matrix[k, index[j]] = matrix[k, index[j]] - w
            elif j not in core:
                rhs[k, 0] = rhs[k, 0] + w * visit(j)
    solution = matrix.solve(rhs)
    values.update({i: solution[k, 0] for i, k in index.items()})
    return [visit(i) for i in range(len(rows))]


def finite_variance(rows, B4, C16):
    ordinary = [1] + [0] * (len(rows) - 1)
    first = [0] * len(rows)
    second = [0] * len(rows)
    counts = Counter({(0, 0, 0): 1})
    generators = []
    power = (1, 0, 0)
    for m in range(1, 10):
        generators.append(power)
        counts.update({tuple(y[i] + power[i] for i in range(3)): n for y, n in list(counts.items())})
        a, b, c = power
        power = c, a + c, b
        second = [a + 2*b + c for a, b, c in zip(
            apply(rows, second), apply(B4, first), apply(C16, ordinary))]
        first = [a + b for a, b in zip(apply(rows, first), apply(B4, ordinary))]
        ordinary = apply(rows, ordinary)

        def overlap(g):
            return sum(v * counts[tuple(y[i] + g[i] for i in range(3))] for y, v in counts.items())

        one = sum(overlap(g) for g in generators)
        both = sum(overlap(tuple(g[i] + sign * h[i] for i in range(3)))
                   for g in generators for h in generators for sign in (-1, 1))
        assert second[0] == 4*m*m*ordinary[0] - 8*m*one + 2*both


def asymptotic_variance():
    expanded = expanded_return_graph(3)
    rows = [[(j, 2 - int(bool(d))) for j, d in row if abs(d) <= 1] for row in expanded]
    reverse = [[] for row in rows]
    for i, row in enumerate(rows):
        for j, w in row:
            reverse[j].append((i, w))
    forward, backward = accessible(rows), accessible(reverse)
    core = forward & backward
    assert len(core) == 179
    order = sorted(core)
    index = {i: k for k, i in enumerate(order)}
    restricted = [[(index[j], w) for j, w in rows[i] if j in core] for i in order]
    lower, upper = logarithmic_perron_bracket(restricted, 1, 500)
    lam = lower.union(upper).exp()
    r = right_eigenvector(rows, backward, core, lam)
    l = right_eigenvector(reverse, forward, core, lam)
    norm = sum(l[i] * r[i] for i in core)
    B4 = [[(j, 2 if d == 0 else -1) for j, d in row if d % 2 == 0] for row in expanded]
    coeff = (4, -1, -2, 1)
    C16 = [[(j, coeff[abs(d)]) for j, d in row] for row in expanded]
    finite_variance(rows, B4, C16)
    Br = [v / arb(4) for v in apply(B4, r)]
    Cr = [v / arb(16) for v in apply(C16, r)]
    first = sum(l[i] * Br[i] for i in forward) / norm
    forcing = [b - first * a for a, b in zip(r, Br)]
    w = pinned_derivative(rows, core, lam, forcing)
    Bw = [v / arb(4) for v in apply(B4, w)]
    second = sum(l[i] * (Cr[i] + 2 * (Bw[i] - first * w[i])) for i in forward) / norm
    variance = second / lam - (first / lam)**2
    assert arb('0.00013236043791443340468427930') < variance < arb('0.00013236043791443340468427933')
    print(f'Variance per ordinary plastic site: {variance} (states {len(rows)}).')
    return variance


if __name__ == '__main__':
    ctx.prec = 240
    tie_curvature()
    actual_laplacian()
    global_cycles()
    asymptotic_variance()
