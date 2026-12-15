"""Certify the four-term search below normalized degree 74 by integer arithmetic."""

from collections import Counter
from math import comb, gcd


# Coefficients are in ascending order of exponent.
CYCLOTOMIC = ((1, 1, 1), (1, 0, 1), (1, -1, 1))  # Phi_3, Phi_4, Phi_6


def divide_exactly(poly, divisor):
    """Return the quotient by a monic divisor, or None for a nonzero remainder."""
    if len(poly) < len(divisor):
        return None
    remainder = poly.copy()
    quotient = [0] * (len(poly) - len(divisor) + 1)
    for offset in reversed(range(len(quotient))):
        leading = remainder.pop()
        quotient[offset] = leading
        for index, coefficient in enumerate(divisor[:-1]):
            remainder[offset + index] -= leading * coefficient
    return None if any(remainder) else quotient


def graeffe(poly):
    """The monic polynomial whose roots are the squares of the input roots."""
    # For P(X)=E(X^2)+XO(X^2), use (-1)^deg(P) (E(X)^2-X O(X)^2).
    result = [0] * len(poly)
    for parity, sign in ((0, 1), (1, -1)):
        terms = [(index, c) for index, c in enumerate(poly[parity::2]) if c]
        for pos, (i, x) in enumerate(terms):
            result[2 * i + parity] += sign * x * x
            for j, y in terms[pos + 1:]:
                result[i + j + parity] += 2 * sign * x * y
    if (len(poly) - 1) % 2:
        result = [-c for c in result]
    return result


def compare_to_sqrt_two(poly):
    """Certify a strict lower bound or a weak upper bound for the measure."""
    degree = len(poly) - 1
    binomial_bound = comb(degree, degree // 2)
    for step in range(1, 9):
        poly = graeffe(poly)
        # The iterate Q has M(Q)=M(P)^(2^step). Its height is at most
        # binomial_bound * M(Q), and M(Q) is at most its coefficient L1 norm.
        threshold = 1 << (1 << (step - 1))
        if max(map(abs, poly)) > binomial_bound * threshold:
            return "above", step
        if sum(map(abs, poly)) <= threshold:
            return "at_or_below", step
    raise ArithmeticError("eight Graeffe steps left an undecided input")


def main():
    counts = Counter()
    above_steps = Counter()
    cyclotomic = {}
    for u in range(2, 37):
        for v in range(1, u):
            if gcd(u, v) != 1:
                continue
            for a in (-5, -4, -3, -2, 2, 3, 4, 5):
                poly = [0] * (2 * u + 1)
                poly[0] = poly[-1] = 1
                poly[u - v] = poly[u + v] = a
                multiplicities = []
                for divisor in CYCLOTOMIC:
                    exponent = 0
                    while (quotient := divide_exactly(poly, divisor)) is not None:
                        poly = quotient
                        exponent += 1
                    multiplicities.append(exponent)
                if poly == [1]:
                    counts["cyclotomic"] += 1
                    cyclotomic[u, v, a] = tuple(multiplicities)
                    continue
                outcome, step = compare_to_sqrt_two(poly)
                counts[outcome] += 1
                if outcome == "above":
                    above_steps[step] += 1

    assert cyclotomic == {(3, 1, 2): (1, 1, 1), (3, 1, 3): (0, 3, 0)}
    assert counts == {"cyclotomic": 2, "above": 3158}
    print(f"Checked {sum(counts.values())} normalized inputs.")
    print(f"Measure one: {cyclotomic} (multiplicities of Phi_3, Phi_4, Phi_6).")
    print(f"Measure in (1, sqrt(2)]: {counts['at_or_below']}.")
    print(f"Above sqrt(2): {counts['above']}.")
    print(f"Counts by Graeffe step: {sorted(above_steps.items())}.")


if __name__ == "__main__":
    main()
