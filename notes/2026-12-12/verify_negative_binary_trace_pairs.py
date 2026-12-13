"""Count ordinary pairs of words with negative trace at Lehmer's Salem number."""

from itertools import product

from flint import arb, ctx, fmpz_poly


# Leading coefficient first for Newton's identities.
LEHMER = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)


def power_traces(last):
    degree = len(LEHMER) - 1
    traces = [degree]
    for j in range(1, last + 1):
        value = j * LEHMER[j] if j <= degree else 0
        for i in range(1, min(degree, j - 1) + 1):
            value += LEHMER[i] * traces[j - i]
        traces.append(-value)
    return traces


def count_pairs(width, traces):
    counts = [0] * (width + 1)
    minimum = [0] * (width + 1)
    digits = [0] * width

    def extend(length, form, weight):
        if form < 0:
            counts[length] += weight
            minimum[length] = min(minimum[length], form)
        if length == width:
            return
        linear = sum(digits[i] * traces[length - i] for i in range(length))
        for value in (-1, 0, 1):
            digits[length] = value
            extend(length + 1, form + traces[0] * value**2 + 2 * linear * value,
                   weight * (2 if value == 0 else 1))

    extend(0, 0, 1)
    return counts, minimum


def main():
    traces = power_traces(127)
    counts, minimum = count_pairs(12, traces)
    assert counts[1:8] == [0] * 7
    assert counts[8:] == [8, 192, 1110, 6668, 73596]
    assert minimum[8] == -4
    # Independent check of all 4^8 ordered pairs using the trace matrix directly.
    words = list(product((0, 1), repeat=8))
    pairs = 0
    for left in words:
        for right in words:
            diff = [a - b for a, b in zip(left, right)]
            form = sum(diff[i] * diff[j] * traces[abs(i - j)]
                       for i in range(8) for j in range(8))
            pairs += form < 0
    assert pairs == counts[8]
    print("Negative ordered-pair counts for widths 8 through 12:", counts[8:])

    ctx.prec = 160
    polynomial = fmpz_poly(list(LEHMER[::-1]))
    lower, upper = arb("1.176280818259917"), arb("1.176280818259918")
    assert polynomial(lower) < 0 < polynomial(upper)
    salem = lower.union(upper)
    a = 1 / salem
    delta = (1 - a) / 8
    block, width = 40, 128
    assert width >= 2 * block and a**block / (1 - a) <= delta
    assert 2 * salem**(width - 1) * delta**2 > (traces[0] - 2) * width**2
    assert (2 * 6143)**10 * salem**6142 < arb(2)**6143
    print("At width 128 the two independent end blocks give probability at least 9/32.")


if __name__ == "__main__":
    main()
