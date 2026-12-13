"""Exact simultaneous primitive-move certificates at the golden ratio and Lehmer number."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod


def endpoints():
    powers = [(1, 0)]
    for _ in range(7):
        a, b = powers[-1]
        powers.append((b, a + b))
    return [
        tuple(sum(v[j] for i, v in enumerate(powers) if word >> i & 1) for j in (0, 1))
        for word in range(256)
    ]


def primitive(a, b, values):
    changed = a ^ b
    sub = changed
    while sub:
        if values[a ^ sub] == values[a]:
            return False
        sub = (sub - 1) & changed
    return True


def admissible_tuples(fibers, edges, values):
    partial = [()]
    for k, fiber in enumerate(fibers):
        partial = [
            row + (word,)
            for row in partial
            for word in fiber
            if all(primitive(row[i], word, values) for i in range(k) if (i, k) in edges)
        ]
    return partial


def check_packing(rows, fibers, numerators, denominator, expected):
    weights = [numerators.get(i, 0) for i in range(len(rows))]
    assert all(0 <= i < len(rows) and w >= 0 for i, w in numerators.items())
    assert sum(weights) == expected
    for k, fiber in enumerate(fibers):
        for word in fiber:
            used = sum(w for w, row in zip(weights, rows) if row[k] == word)
            assert len(fiber) * used <= denominator


def main():
    values = endpoints()
    shifts = [values[1 << i] for i in (2, 5, 6)]
    corners = [
        tuple(values[1 << 4][j] + sum(v[j] for i, v in enumerate(shifts) if k >> i & 1)
              for j in (0, 1))
        for k in range(8)
    ]
    fibers = [[word for word, endpoint in enumerate(values) if endpoint == c] for c in corners]
    edge_set = {(i, j) for i in range(8) for j in range(i + 1, 8) if (i ^ j).bit_count() == 1}
    diagonal = tuple(b - a for a, b in zip(corners[3], corners[4]))
    assert diagonal == values[1 << 3]
    full = admissible_tuples(fibers, edge_set | {(3, 4)}, values)
    assert len(full) == 48
    marked = {16, 15, 43, 44, 64, 51, 52, 75, 76, 63, 83, 84}
    assert all(sum(word in marked for word in row) == 3 for row in full)
    charge = sum(Fraction(len(set(group) & marked), 3 * len(group)) for group in fibers)
    assert charge == Fraction(89, 90)
    scarce = {0:15, 3:9, 4:3, 5:9, 8:1, 11:8, 14:11, 15:4, 16:2, 18:10, 21:12,
              24:2, 25:13, 27:5, 28:1, 30:13, 32:12, 36:4, 37:11, 39:7,
              42:14, 45:2, 47:10}
    check_packing(full, fibers, scarce, 180, 178)

    faces = {(i, j) for i, j in product(range(8), repeat=2) if i < j and (i ^ j).bit_count() <= 2}
    face_rows = admissible_tuples(fibers, faces, values)
    assert len(face_rows) == 56
    weights = {2:1, 7:4, 8:1, 10:1, 12:5, 15:6, 16:1, 18:1, 20:5, 23:6, 26:4,
               29:1, 32:1, 35:2, 39:1, 41:4, 44:1, 48:4, 53:6, 54:5}
    check_packing(face_rows, fibers, weights, 60, 60)
    print("48 primitive sections for the 13 power moves; optimum mass 89/90.")
    print("56 primitive sections for the cube edges and face diagonals; optimum mass 1.")


def power_words(polynomial, length, offset=0):
    degree = len(polynomial) - 1
    power = (1,) + (0,) * (degree - 1)
    values = [(0,) * degree]
    for j in range(offset + length):
        if j >= offset:
            values += [tuple(x + y for x, y in zip(value, power)) for value in values]
        power = tuple(x - polynomial[i] * power[-1] for i, x in enumerate((0,) + power[:-1]))
    return values


def lehmer_check():
    weights = {
        7752: 1, 7176: -1, 6152: 1, 7681: -1, 3808: -1, 7179: 1, 6155: -1,
        3552: 1, 480: -1, 3528: -1, 2504: 1, 3784: 1, 3720: -1, 65586: -1,
    }
    polynomial = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    low = power_words(polynomial, 12)
    high = power_words(polynomial, 11, offset=12)
    low_groups = defaultdict(list)
    for word, value in enumerate(low):
        low_groups[value].append(word)

    coefficients = Counter()
    defect = Fraction()
    total_weight = 0
    lower, upper = Fraction(1176, 1000), Fraction(1177, 1000)
    assert sum(a * lower**j for j, a in enumerate(polynomial)) < 0
    assert sum(a * upper**j for j, a in enumerate(polynomial)) > 0

    for word, weight in weights.items():
        assert sum(upper**j for j in range(23) if word >> j & 1) < lower**23
        target = tuple(x + y for x, y in zip(low[word % 4096], high[word // 4096]))
        fiber = []
        for high_word, high_value in enumerate(high):
            remainder = tuple(y - x for x, y in zip(high_value, target))
            fiber.extend((high_word << 12) + w for w in low_groups.get(remainder, ()))

        masks = []
        differences = (w ^ word for w in fiber if w != word)
        for mask in sorted(differences, key=int.bit_count):
            if not any((mask & s) == s for s in masks):
                masks.append(mask)
        signs = {s: 1 if (word & s) < (s ^ (word & s)) else -1 for s in masks}
        for k in range(2, len(masks) + 1, 2):
            for subset in combinations(sorted(masks), k):
                coefficients[subset] += weight * prod(signs[s] for s in subset)
        factor = 2 ** len(masks)
        defect += weight * (Fraction(factor, len(fiber)) - 1)
        total_weight += abs(weight) * factor

    assert not any(coefficients.values())
    assert defect == Fraction(2, 15) and total_weight == 88
    print("Lehmer-number obstruction: all even-moment coefficients cancel; defect 2/15, budget 88.")


if __name__ == "__main__":
    main()
    lehmer_check()
