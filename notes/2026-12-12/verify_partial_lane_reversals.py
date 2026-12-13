"""Check the dyadic permutations, a modular word graph, and the Salem margins."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod


def partial_site(index, bit, width):
    return index if index & (1 << bit) else index ^ (width - (2 << bit))


def endpoint(bits, powers, prime):
    return sum(power for place, power in enumerate(powers) if bits & (1 << place)) % prime


def cost_ratio(first, second):
    first_counts = Counter(first)
    pair_counts = Counter(zip(first, second))
    return Fraction(
        prod(count**count for count in first_counts.values()),
        prod(count**count for count in pair_counts.values()),
    )


def check_prefix_flips():
    for bits in range(2, 8):
        width = 1 << bits
        for j in range(bits-1):
            for index in range(width):
                other = partial_site(index, j, width)
                other = (width - 1) ^ other
                other = partial_site(other, j, width)
                assert other == index ^ ((2 << j) - 1)


def check_word_graph():
    prime, x, width = 503, 52, 8
    assert all(prime % i for i in range(2, 23))
    assert pow(x, 251, prime) == 1 and x != 1
    assert all(251 % i for i in range(2, 16))
    powers = [pow(x, i, prime) for i in range(width)]
    words = range(1 << width)
    original = [endpoint(bits, powers, prime) for bits in words]
    reversed_word = [endpoint(bits, powers[::-1], prime) for bits in words]
    assert cost_ratio(original, reversed_word) == 1
    support = len(set(original))
    assert support == 222
    costs = []
    for j, count in enumerate((248, 256)):
        places = [partial_site(i, j, width) for i in range(width)]
        permuted = [powers[i] for i in places]
        second = [endpoint(bits, permuted, prime) for bits in words]
        assert len(set(zip(original, second))) == count
        costs.append(cost_ratio(original, second))
    for s in range(len(costs)+1):
        for chosen in combinations(costs, s):
            size = 1 << (s+1)
            right = Fraction(support**len(words))
            for rank, ratio in enumerate(sorted(chosen), start=1):
                right *= ratio ** (size >> rank)
            assert (1 << (size*len(words))) <= right

    for packet_bits in (1, 2):
        packet = 1 << packet_bits
        packet_words = 1 << packet
        counts = Counter(endpoint(bits, powers[:packet], prime) for bits in range(packet_words))
        entropy_ratio = Fraction(packet_words**packet_words, prod(v**v for v in counts.values()))
        eligible = costs[packet_bits-1:]
        for s in range(len(eligible)+1):
            for chosen in combinations(eligible, s):
                size = 1 << s
                right = Fraction(support**len(words))
                for rank, ratio in enumerate(sorted(chosen), start=1):
                    right *= ratio ** (2*size >> rank)
                assert entropy_ratio ** (size * len(words) // packet_words) <= right


def check_large_prime_margins():
    width, lane = 6142, 3071
    lower, upper, scale = 117628, 117629, 100000
    assert lower**(3*lane) > (1 << 2157)*scale**(3*lane)
    # The lower bound for L_0 squared is lambda^(4*lane) / Y.
    assert lower**(4*lane) > (
        (1 << 1302)*(1+2*width)**10 * upper**(width-1)
        * scale**(4*lane-(width-1))
    )
    # Four-site lane period, with three final sites fixed.
    m = 1535
    assert lower**(8*m+4) > (1 << 2761) * (1+2*m)**10 * scale**(8*m+4)
    assert lower**(8*m+4) > (
        (1 << 1187) * (1+2*m)**10 * (1+8*m)**10 * upper**(4*m-1)
        * scale**(4*m+5)
    )
    assert lower**(12*m+4) > (1 << 4199) * (1+2*m)**10 * scale**(12*m+4)
    assert upper**4 < 2*scale**4

    # Uniform integral norm cutoff, including all 6143 positions and both degrees.
    assert (6143**20) * upper**6142 < (1 << 6142) * scale**6142
    assert upper**2 < 2*scale**2


if __name__ == "__main__":
    check_prefix_flips()
    check_word_graph()
    check_large_prime_margins()
    print("All dyadic prefix flips through width 128 verified.")
    print("p=503: 222 endpoints, 248 and 256 joint readings; exact entropy bounds pass.")
    print("The 6144-bit prime margins exceed 2^2157 pairs and 2^651 in one fiber; scale two gives 2^2761 and 2^1187.")
