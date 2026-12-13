"""Check the signed-pattern partition bound for the golden ratio and a prime root."""

from collections import Counter
from fractions import Fraction
from itertools import permutations
from math import comb, factorial, prod


def pair_contains(word, pattern):
    return all((word_mask & mask) == mask for word_mask, mask in zip(word, pattern))


def normalized(word):
    support = word[0] | word[1]
    shift = (support & -support).bit_length() - 1
    return word[0] >> shift, word[1] >> shift


def weight(word):
    return (word[0] | word[1]).bit_count()


def subset_values(length):
    # The two integers are the coefficients of 1 and phi, where phi**2=1+phi.
    values = [(0, 0)]
    a, b = 1, 0
    for _ in range(length):
        values += [(x + a, y + b) for x, y in values]
        a, b = b, a + b
    return values


def cycle_key(steps):
    opposite = tuple(-i for i in reversed(steps))
    return min(word[i:] + word[:i] for word in (steps, opposite)
               for i in range(len(word)))


def check_example(values, length, allowed):
    trials = allowed.bit_count()
    zeros = []
    for positive, value in enumerate(values):
        if positive & ~allowed:
            continue
        available = allowed ^ positive
        negative = available
        while True:
            if values[negative] == value:
                zeros.append((positive, negative))
            if not negative:
                break
            negative = (negative - 1) & available

    minimal = []
    for word in sorted(zeros, key=weight)[1:]:
        if not any(pair_contains(word, earlier) for earlier in minimal):
            minimal.append(word)
    patterns = set(map(normalized, minimal))
    strata = Counter(map(weight, zeros))
    occurrences = Counter(map(weight, minimal))
    normalized_counts = Counter(map(weight, patterns))
    for s in normalized_counts:
        counts = sum(not (((pos | neg) << shift) & ~allowed)
                     for pos, neg in patterns if weight((pos, neg)) == s
                     for shift in range(length))
        assert occurrences[s] == counts <= trials * normalized_counts[s]

    # The exact mass of a binary subset under digit probability 1/3,
    # written as an integer with common denominator 3**length.
    masses = Counter()
    for mask, value in enumerate(values):
        if not mask & ~allowed:
            masses[value] += 2**(trials - mask.bit_count())
    collision = Fraction(sum(m*m for m in masses.values()), 9**trials)
    t = Fraction(2, 5)
    normalizer = (1 + 2*t)**trials
    assert collision * normalizer == sum(count*t**s for s, count in strata.items())
    for limit in range(trials + 1):
        tail = sum(comb(trials, j)*(2*t)**j for j in range(limit+1, trials+1))
        mass = sum(count*t**s for s, count in strata.items() if s <= limit)
        upper = prod((1+t**s)**count for s, count in occurrences.items() if s <= limit)
        assert normalizer / len(masses) - tail <= mass <= upper

    # Check rotation and reversal on all signed step orders of the short patterns.
    for s, count in normalized_counts.items():
        if s > 5:
            continue
        cycles = set()
        for pos, neg in patterns:
            if weight((pos, neg)) != s:
                continue
            steps = [j+1 if pos >> j & 1 else -(j+1) for j in range(length)
                     if (pos | neg) >> j & 1]
            cycles.update(cycle_key(order) for order in permutations(steps))
        assert 2*len(cycles) == count*factorial(s-1)
    return strata, normalized_counts


def main():
    length = 9
    native = subset_values(length)
    full = (1 << length) - 1
    native_counts = check_example(native, length, full)
    for allowed in range(1, full):
        check_example(native, length, allowed)
    print(f"Verified every nonempty mask on {length} sites.")
    print(f"Native normalized minimal patterns {dict(sorted(native_counts[1].items()))}")
    for p in (41, 65521):
        x = next(a for a in range(p) if (a*a-a-1) % p == 0)
        reduced = [(a + b*x) % p for a, b in native]
        observed = check_example(reduced, length, full)
        if p == 65521:
            assert length**2 * Fraction(5, 3)**length < p
            assert observed == native_counts
        else:
            assert sum(observed[0].values()) > sum(native_counts[0].values())
        print(f"Prime {p}, root {x}: {dict(sorted(observed[1].items()))}")
    print("All truncated bounds, translated occurrences and short cycle counts agree.")


if __name__ == "__main__":
    main()
