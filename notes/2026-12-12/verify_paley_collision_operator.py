"""Verify the collision law, Paley fourth trace, Pell identity and exponent margin."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product


def words_at(mark, width, prime):
    sums = [0]
    power = 1
    for _ in range(width):
        sums += [(value + power) % prime for value in sums]
        power = power * mark % prime
    return sums


def differences(sums, prime):
    counts = Counter(sums)
    result = Counter()
    for a, na in counts.items():
        for b, nb in counts.items():
            result[(a - b) % prime] += na * nb
    return result


def check_operator(prime, mark, width):
    y = mark * mark % prime
    even = words_at(y, (width + 1) // 2, prime)
    odd = words_at(y, width // 2, prime)
    fibers = defaultdict(list)
    for even_value, odd_value in product(even, odd):
        fibers[(even_value + mark * odd_value) % prime].append(odd_value)

    weights = Counter()
    for fiber in fibers.values():
        for left, right in product(fiber, repeat=2):
            weights[(left - right) % prime] += 1
    even_diff = differences(even, prime)
    odd_diff = differences(odd, prime)
    factored = {z: count * even_diff[-mark * z % prime] for z, count in odd_diff.items()}
    assert weights == Counter({z: count for z, count in factored.items() if count})
    assert max(weights.values()) == weights[0]
    assert sum(weights.values()) == sum(count**2 for count in Counter(words_at(mark, width, prime)).values())

    total = sum(weights.values())
    sites = sorted(weights)
    signs = {}
    for u, v in product(sites, repeat=2):
        t = (u - v) % prime
        if t not in signs:
            if not t:
                signs[t] = 0
            else:
                signs[t] = 1 if pow(t, (prime - 1) // 2, prime) == 1 else -1
    adjacency = [[signs[(u-v) % prime] for v in sites] for u in sites]
    weights_by_site = [weights[z] for z in sites]

    # The matrix of T in the point basis carries the weight on its column.
    kernel = [[sign * weight for sign, weight in zip(row, weights_by_site)] for row in adjacency]
    columns = list(zip(*kernel))
    squared = [[sum(a*b for a, b in zip(row, column)) for column in columns] for row in kernel]
    trace = sum(squared[i][j] * squared[j][i] for i in range(len(sites)) for j in range(len(sites)))
    factored_trace = 0
    for u, row_u in enumerate(adjacency):
        for v, row_v in enumerate(adjacency):
            inner = sum(a*b*w for a, b, w in zip(row_u, row_v, weights_by_site))
            factored_trace += weights_by_site[u] * weights_by_site[v] * inner**2
    assert trace == factored_trace
    diagonal = sum(w*w * (total-w)**2 for w in weights_by_site)
    assert trace >= diagonal >= (total - weights[0])**2 * sum(w*w for w in weights_by_site)
    assert len(sites) * trace >= (total**2 - sum(w*w for w in weights_by_site))**2

    if len(sites) <= 8:
        masks = [[i for i, present in enumerate(bits) if present] for bits in product((0, 1), repeat=len(sites))]
        for left, right in product(masks, repeat=2):
            bias = sum(weights_by_site[i]*weights_by_site[j]*adjacency[i][j] for i in left for j in right)
            mass = sum(weights_by_site[i] for i in left)*sum(weights_by_site[j] for j in right)
            assert bias**4 <= trace * mass**2
    return len(fibers), len(sites), Fraction(weights[0], total), Fraction(trace, total**4)


def check_unweighted_prefixes(prime, mark):
    signs = [0] + [1 if pow(t, (prime-1)//2, prime) == 1 else -1 for t in range(1, prime)]

    def fourth_numerator(sites):
        return sum(
            sum(signs[(z-u) % prime] * signs[(z-v) % prime] for z in sites)**2
            for u, v in product(sites, repeat=2)
        )

    width = prime.bit_length()-1
    for j in range((width+1)//2, width+1):
        sites = set(words_at(mark, j, prime))
        size = len(sites)
        numerator = fourth_numerator(sites)
        assert numerator >= size*(size-1)**2
        for start in range(width-j+1):
            block = {v*pow(mark, start, prime) % prime for v in sites}
            assert fourth_numerator(block) == numerator
        if size <= 10:
            direct = sum(
                signs[(a-b) * (b-c) * (c-d) * (d-a) % prime]
                for a, b, c, d in product(sites, repeat=4)
            )
            assert direct == numerator



def lehmer_polynomial(x):
    return x**10 + x**9 - x**7 - x**6 - x**5 - x**4 - x**3 + x + 1


def check_example_margin():
    lower = Fraction(47, 40)
    upper = Fraction(1177, 1000)
    assert lehmer_polynomial(lower) < 0 < lehmer_polynomial(upper)
    assert upper**2 < 2
    a = 1 - lower**-4
    t = upper - 1
    margin = a + a**2/6 + a**3/15 - 2*(t - t**2/2 + t**3/3)
    assert margin > (Fraction(4, 32) + Fraction(1, 100))*2*Fraction(7, 10)
    # The first four terms of exp(7/10) already exceed 2.
    v = Fraction(7, 10)
    assert 1 + v + v**2/2 + v**3/6 > 2


def check_pell_identity():
    for u, w, z in product(range(-5, 6), repeat=3):
        a = 2*z - u - w
        b = (z-u)*(z-w)
        assert a*a - 4*b == (u-w)**2
        assert 2*a + 2*u + 2*w == 4*z


if __name__ == "__main__":
    check_example_margin()
    check_pell_identity()
    checked = 0
    for prime in (7, 13, 17, 19, 29, 37):
        for mark in range(1, prime):
            check_unweighted_prefixes(prime, mark)
            for width in {prime.bit_length()-1, prime.bit_length()-2}:
                check_operator(prime, mark, width)
                checked += 1
    for prime, mark in ((89, 74), (131, 103), (257, 3)):
        y, support, peak, trace = check_operator(prime, mark, prime.bit_length()-1)
        print(f"p={prime}, x={mark}, Y={y}, support={support}, peak={peak}, fourth trace={trace}")
    prime = 2**89 - 1
    mark = 73305401628558440997814828
    assert lehmer_polynomial(mark) % prime == 0
    for width in (12, 13):
        assert (2*width)**10 * Fraction(1177, 1000)**(width-1) < prime
        y, support, peak, trace = check_operator(prime, mark, width)
        assert support > 1
        print(f"degree-ten reduction, width={width}, Y={y}, support={support}, peak={peak}, fourth trace={trace}")
    print(f"Passed {checked + 5} operator cases, the Pell identity and the exact exponent margin.")
