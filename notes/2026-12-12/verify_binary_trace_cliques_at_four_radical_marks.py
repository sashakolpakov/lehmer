"""Check native trace decomposition and rational margins for the four marks."""

from itertools import product

from flint import fmpz_poly

from verify_negative_binary_trace_pairs import LEHMER, power_traces


def signature_trace(word, traces):
    return sum(
        first * second * traces[abs(i - j)]
        for i, first in enumerate(word)
        for j, second in enumerate(word)
    )


def main():
    base = fmpz_poly(list(reversed(LEHMER)))
    variable = fmpz_poly([0, 1])
    radical = base(variable**2)
    assert radical.factor() == (1, [(radical, 1)])
    assert base.factor() == (1, [(base, 1)])
    # The positive Salem root lies in this interval by the existing bracket.
    lower = 117628
    upper = 117629
    scale = 100000
    assert sum(c * lower**i * scale**(10 - i) for i, c in enumerate(base)) < 0
    assert sum(c * upper**i * scale**(10 - i) for i, c in enumerate(base)) > 0
    width = 6143
    lane = 3071
    assert lower**1535 > 2 * scale**1535
    assert lower**3070 > 2**683 * (64 * lane)**2 * scale**3070
    assert (2 * width)**20 * upper**6142 < 2**width * scale**6142

    base_traces = power_traces(7)
    # Newton sums of P(X²), independently obtained from its reversed coefficients.
    radical_traces = [radical.degree()]
    for j in range(1, 8):
        coefficients = list(reversed(radical.coeffs()))
        radical_traces.append(
            -j * coefficients[j]
            - sum(coefficients[i] * radical_traces[j-i] for i in range(1, j))
        )
    for word in product((-1, 0, 1), repeat=8):
        lane_sum = signature_trace(word[::2], base_traces) + signature_trace(word[1::2], base_traces)
        assert signature_trace(word, radical_traces) == 2 * lane_sum
    print("All 6561 width-eight signed differences split by parity.")
    print("Degree twenty, norm transfer, and both strict cliques larger than 2^683 verified.")


if __name__ == "__main__":
    main()
