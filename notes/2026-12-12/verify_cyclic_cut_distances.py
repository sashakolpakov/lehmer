"""Compare every set of cyclic readings with independent block sums on finite examples."""

from collections import Counter
from itertools import combinations, product
from math import ceil, prod


def ordinary(word, x, p):
    return sum(bit * pow(x, j, p) for j, bit in enumerate(word)) % p


def rotate(word, i):
    return word[i:] + word[:i]


def check_code(p, x, n):
    assert pow(x, n, p) != 1
    words = list(product((0, 1), repeat=n))
    codes = [tuple(ordinary(rotate(word, i), x, p) for i in range(n)) for word in words]
    sizes = [len({ordinary(word[:i], x, p) for word in words}) for i in range(n + 1)]
    width = next((i for i in range(1, n + 1) if sizes[i] < 2**i), n + 1)
    distance = min(sum(a != b for a, b in zip(first, second)) for first, second in combinations(codes, 2))
    assert distance == width - 1

    full_counts = []
    for count in range(1, n + 1):
        max_outputs = 0
        for cuts in combinations(range(n), count):
            gaps = [b - a for a, b in zip(cuts, cuts[1:])]
            gaps.append(n + cuts[0] - cuts[-1])
            outputs = {tuple(code[i] for i in cuts) for code in codes}
            assert len(outputs) == prod(sizes[gap] for gap in gaps)
            assert (len(outputs) == len(words)) == (max(gaps) < width)
            max_outputs = max(max_outputs, len(outputs))
        if max_outputs == len(words):
            full_counts.append(count)
    assert min(full_counts) == ceil(n / (width - 1))
    if width <= n:
        for i, j in combinations(range(n), 2):
            assert len({(code[i], code[j]) for code in codes}) > sizes[n]
    print(f"p={p}, x={x}, n={n}, endpoints={sizes[n]}, shortest width={width}, distance={distance}")
    return words, codes


def main():
    words, codes = check_code(53, 7, 5)
    assert next(j for j in range(1, 53) if pow(7, j, 53) == 1) == 26
    by_endpoint = Counter(code[0] for code in codes)
    colliding_words = {word for word, code in zip(words, codes) if by_endpoint[code[0]] > 1}
    assert colliding_words == {(0, 0, 1, 0, 0), (1, 1, 0, 1, 1)}
    assert len({(code[0], ordinary(word[::-1], 7, 53)) for code, word in zip(codes, words)}) == 31
    check_code(71, 3, 6)
    check_code(19, 8, 9)
    check_code(67, 2, 6)
    assert 6143 // 11 - 32 == 526
    assert ceil(6143 / 10) == 615


if __name__ == "__main__":
    main()
