"""Integer checks for propagation of end-bit dependence and the rectangle count."""

from collections import Counter


def add_bit(counts, step, prime):
    shifted = Counter({(t + step) % prime: n for t, n in counts.items()})
    return counts + shifted


def table_stats(interior, last, prime):
    support = set(interior)
    first = support | {(a + 1) % prime for a in support}
    full = first | {(a + last) % prime for a in first}
    defects = {}
    for t in full:
        entries = tuple(
            interior[(t - i - last * j) % prime]
            for i in range(2) for j in range(2)
        )
        if entries[0] * entries[3] != entries[1] * entries[2]:
            defects[t] = entries
    return defects, (len(support), len(first), len(full))


def check_rectangles(interior, last, prime, sizes):
    remaining = set(interior)
    enlarged = set()
    count = 0
    while remaining:
        corner = remaining.pop()
        points = {corner}
        pending = [corner]
        while pending:
            point = pending.pop()
            for step in (1, -1, last, -last):
                neighbor = (point + step) % prime
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    points.add(neighbor)
                    pending.append(neighbor)
        origins = [t for t in points if (t-1) % prime not in points
                   and (t-last) % prime not in points]
        assert len(origins) == 1
        origin = origins[0]
        height = 1
        while (origin + height*last) % prime in points:
            height += 1
        width = 1
        while (origin + width) % prime in points:
            width += 1
        assert len(points) == width * height
        for i in range(width):
            for j in range(height):
                t = (origin + i + j*last) % prime
                assert t in points
                assert interior[t] * interior[origin] == (
                    interior[(origin+i) % prime] * interior[(origin+j*last) % prime]
                )
        extension = {
            (origin + i + j * last) % prime
            for i in range(width + 1) for j in range(height + 1)
        }
        assert len(extension) == (width + 1) * (height + 1)
        assert extension.isdisjoint(enlarged)
        enlarged.update(extension)
        count += 1
    assert len(enlarged) == sizes[2]
    assert sizes[2] - 2*sizes[1] + sizes[0] == count
    return count


def check_marks():
    marks = rectangles = curves = 0
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
    for prime in primes:
        for mark in range(1, prime):
            marks += 1
            interior = Counter({0: 1})
            step = mark
            positive = []
            for distance in range(1, 30):
                defects, sizes = table_stats(interior, step, prime)
                positive.append(bool(defects))
                curves += 1
                if not defects:
                    assert sizes[0] < prime
                    check_rectangles(interior, step, prime, sizes)
                    rectangles += 1
                interior = add_bit(interior, step, prime)
                step = step * mark % prime
            s = positive.index(True) + 1
            for i in range(len(positive) - s):
                if positive[i]:
                    assert any(positive[i+1:i+s+1])
    return marks, rectangles, curves


def example():
    for mark in (27, 729):
        p = 5171
        interior = Counter({0: 1})
        for i in range(1, 11):
            interior = add_bit(interior, pow(mark, i, p), p)
        last = pow(mark, 11, p)
        defects, sizes = table_stats(interior, last, p)
        if mark == 27:
            assert sizes == (576, 912, 1444)
            assert not defects
            assert check_rectangles(interior, last, p, sizes) == 196
        else:
            assert len(defects) == 88 and sizes[2] == 402
            assert sum(sum(entries) for entries in defects.values()) == 2478
            assert defects[0] == (19, 7, 7, 2)


if __name__ == "__main__":
    check = check_marks()
    example()
    print(f"Verified {check[2]} tables of distances at {check[0]} marks,"
          f" including {check[1]} exact rectangle decompositions and the paired example.")
