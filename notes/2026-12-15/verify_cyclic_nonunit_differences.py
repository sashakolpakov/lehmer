"""Check the two length-eight cyclic constructions by exact integer enumeration."""

from collections import Counter
from math import gcd, isqrt


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p) + 1))


def order(x, p):
    power = x % p
    length = 1
    while power != 1:
        power = power * x % p
        length += 1
    return length


def sums(n, x, modulus):
    words = [0]
    power = 1
    for _ in range(n):
        words += [(s + power) % modulus for s in words]
        power = power * x % modulus
    return words


def golden_sums(n, linear):
    # Coordinates on (1,X), with X^2 + linear*X - 1 = 0.
    words = [(0, 0)]
    a, b = 1, 0
    for _ in range(n):
        words += [(u + a, v + b) for u, v in words]
        a, b = b, a - linear * b
    return words


def counts(words):
    frequencies = Counter(words)
    return len(frequencies), sum(f * f for f in frequencies.values())


def verify_modulus():
    p, q, t = 239, 271, 16
    assert prime(p) and prime(q)
    assert (order(t, p), order(t, q)) == (119, 135)
    words = sums(8, t, p * q)
    for modulus, linear in [(p, -1), (q, 1)]:
        native = golden_sums(8, linear)
        modular = [w % modulus for w in words]
        assert len(set(zip(native, modular))) == len(set(native)) == len(set(modular))
        assert counts(native) == (88, 912)
    result = Counter(gcd(p * q, a - b) for a in words for b in words)
    assert result == {1: 63968, p: 656, q: 656, p * q: 256}


def verify_selected_pair():
    n, k = 8, 3
    trials = []
    for p in range(2 ** (n - 1) + 1, 2**n):
        if prime(p):
            for x in range(1, p):
                if order(x, p) ** 3 > p:
                    support, pairs = counts(sums(k, x, p))
                    trials.append((support, pairs, p, x))
    by_support = min(trials, key=lambda t: (t[0], t[2], t[3]))
    by_collisions = min(trials, key=lambda t: (-t[1], t[2], t[3]))
    assert by_support == by_collisions == (7, 10, 131, 11)
    p, x = by_support[2:]
    assert counts(sums(n, x, p)) == (87, 914)
    step = pow(x, -1, p)
    for j in range(n):
        sites = set(sums(j, x, p))
        boundary = sum((y + step) % p not in sites for y in sites)
        assert len(sites) + boundary == len(set(sums(j + 1, x, p)))


if __name__ == "__main__":
    verify_modulus()
    verify_selected_pair()
    print("Length-eight prime selection, gcd counts, and cycle boundaries passed.")
