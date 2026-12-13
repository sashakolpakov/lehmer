"""Count all redundant arithmetic-progression sums at Lehmer's Salem number."""

from fractions import Fraction


# The coefficients of powers zero through nine. The leading coefficient is one.
COEFFICIENTS = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1)
EXPECTED_SPANS = (12, 12, 14, 16, 16, 18, 20, 20, 21, 28, 28, 30, 35, 36, 38, 45, 56)
SPAN_LIMIT = 540


def powers_through(limit):
    powers = [(1,) + (0,) * (len(COEFFICIENTS) - 1)]
    for _ in range(limit):
        shifted = (0,) + powers[-1][:-1]
        leading = powers[-1][-1]
        powers.append(tuple(a - leading * c for a, c in zip(shifted, COEFFICIENTS)))
    return powers


def possible_steps(span):
    if span == 0:
        return [1]
    return [q for q in range(1, span + 1) if span % q == 0]


def progression_value(powers, start, span, step):
    return tuple(map(sum, zip(*powers[start : start + span + 1 : step])))


def repeated_spans(powers):
    repeated = []
    for parity in (0, 1):
        double_center = SPAN_LIMIT - (SPAN_LIMIT - parity) % 2
        previous_values = set()
        for span in range(parity, double_center + 1, 2):
            start = (double_center - span) // 2
            for step in possible_steps(span):
                value = progression_value(powers, start, span, step)
                if value in previous_values:
                    repeated.append(span)
                previous_values.add(value)
    return tuple(sorted(repeated))


def check_against_all_translations(powers, width):
    values = set()
    masks = 0
    for span in range(width):
        for step in possible_steps(span):
            for start in range(width - span):
                values.add(progression_value(powers, start, span, step))
                masks += 1
    assert masks - len(values) == sum(max(0, width - w) for w in EXPECTED_SPANS)


def main():
    x = Fraction(7, 6)
    value = x**10 + sum(c * x**k for k, c in enumerate(COEFFICIENTS))
    assert value == Fraction(-13481789, 60466176)
    powers = powers_through(SPAN_LIMIT)
    assert repeated_spans(powers) == EXPECTED_SPANS
    assert len(EXPECTED_SPANS) == 17 and sum(EXPECTED_SPANS) == 445
    for width in (1, 12, 13, 22, 45, 56, 73):
        check_against_all_translations(powers, width)
    print("17 repeated shapes, total span 445. Finite-width counts agree.")


if __name__ == "__main__":
    main()
