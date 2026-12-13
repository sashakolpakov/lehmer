"""Check directed path, matching, and spectral count formulas using exact subset sums."""
from collections import Counter
from fractions import Fraction


def multiply(point):
    # In Z[phi], phi^2 = phi + 1.
    a, b = point
    return b, a + b


def divide(point):
    a, b = point
    return b-a, a


def digit_set(width, cap):
    points = {(0, 0)}
    for _ in range(width):
        dilated = map(multiply, points)
        points = {(a+k, b) for a, b in dilated for k in range(-cap, cap+1)}
    return points - {(0, 0)}


def path_counts(points):
    counts = Counter()
    for vertex in points:
        if divide(vertex) in points:
            continue
        length = 0
        while vertex in points:
            length += 1
            vertex = multiply(vertex)
        counts[length] += 1
    assert sum(k*count for k, count in counts.items()) == len(points)
    return counts


def nullity(counts):
    return sum(count for k, count in counts.items() if k % 2)


def verify(width, cap):
    points = digit_set(width, cap)
    counts = path_counts(points)
    intersection = points.intersection(map(multiply, points))
    number_paths = sum(counts.values())
    assert len(points)-len(intersection) == number_paths
    assert nullity(counts)+nullity(path_counts(intersection)) == number_paths
    survival = [len(points)]
    current = points
    for _ in range(max(counts)+1):
        current = points.intersection(map(multiply, current))
        survival.append(len(current))
    for k in range(1,max(counts)+1):
        assert survival[k-1]-2*survival[k]+survival[k+1] == counts[k]
    fractions = [Fraction(1, 7), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3)]
    for z in fractions:
        inside = sum(((k+1)*z.numerator//z.denominator)*count for k, count in counts.items())
        assert abs(Fraction(inside)-z*len(points)) <= number_paths
    print(f"width {width}, cap {cap}, vertices {len(points)}, edges {len(intersection)}, "
          f"odd paths {nullity(counts)}, largest path {max(counts)}")


def check_prime_marks():
    marks = 0
    for p in (17, 43, 101, 257):
        n = p.bit_length()-1
        for x in range(2, p-1):
            sets = [{0}]
            for _ in range(n):
                shifted = {x*a % p for a in sets[-1]}
                sets.append(shifted | {(a+1) % p for a in shifted})
            vertices = sets[-1] - {0}
            remaining = set(vertices)
            inverse = pow(x, -1, p)
            paths, cycles = [], []
            for start in vertices:
                if start*inverse % p in vertices:
                    continue
                v, length = start, 0
                while v in remaining:
                    remaining.remove(v)
                    length += 1
                    v = v*x % p
                paths.append(length)
            while remaining:
                v, length = next(iter(remaining)), 0
                while v in remaining:
                    remaining.remove(v)
                    length += 1
                    v = v*x % p
                cycles.append(length)
            for k in range(2, n+1):
                count = (sum((l+1)//(k+1) for l in paths)
                         + sum(2*(l//(2*(k+1)))+1 for l in cycles))
                assert 2*(k+1)*count >= len(sets[n-k+1])-1
                assert 4*(k+1)*count*len(sets[k-1]) >= len(vertices)
            marks += 1
    print(f"Both unthickened spectral inequalities passed at all widths tested for {marks} prime marks.")


def check_lehmer_mark():
    from sympy import Poly, Rational, isprime, n_order, symbols

    t = symbols("t")
    # z^(-5) P(z) expressed in the reciprocal trace coordinate t=z+1/z.
    trace = Poly(t**5 + t**4 - 5*t**3 - 5*t**2 + 4*t + 3, t)
    p = Poly(t**10+t**9-t**7-t**6-t**5-t**4-t**3+t+1,t)
    assert p.is_irreducible
    assert (t**5*trace.as_expr().subs(t,t+1/t)-p.as_expr()).expand() == 0
    assert trace.count_roots(-2,2) == 4
    assert p.eval(1) < 0 < p.eval(Rational(1177,1000))
    prime, mark = 2**89-1, 73305401628558440997814828
    assert isprime(prime) and p.eval(mark) % prime == 0
    assert n_order(mark,prime) == (prime-1)//2
    assert 89**10 * 1177**88 < prime * 1000**88
    print("Width 88: the one-step graph transfers at the specified Lehmer prime.")


if __name__ == "__main__":
    check_lehmer_mark()
    check_prime_marks()
    verify(8, 2)
    verify(13, 4)
