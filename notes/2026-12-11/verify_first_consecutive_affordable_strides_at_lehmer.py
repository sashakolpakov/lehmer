"""Decide the exact neutral arc inequalities up to Lehmer's first consecutive hits."""

from functools import cache

from sympy import Poly, Rational, floor, symbols


SCALE = 10**20


def product(left, right):
    endpoints = [a * b for a in left for b in right]
    return min(endpoints) // SCALE, -((-max(endpoints)) // SCALE)


def chebyshev_interval(trace_root):
    """Evaluate z^m+z^(-m) at an isolated trace using outward-rounded integer bounds."""

    @cache
    def evaluate(index):
        if index == 0:
            return 2 * SCALE, 2 * SCALE
        if index == 1:
            return trace_root
        half = index // 2
        lower, upper = product(evaluate(half), evaluate(index - half))
        sub_lower, sub_upper = evaluate(index % 2)
        return lower - sub_upper, upper - sub_lower

    return evaluate


def main():
    x = symbols("x")
    trace = Poly(x**5 + x**4 - 5*x**3 - 5*x**2 + 4*x + 3, x)
    intervals = trace.intervals(eps=Rational(1, 2 * SCALE))
    conjugates = [
        chebyshev_interval((int(floor(lo * SCALE)), int(floor(hi * SCALE)) + 1))
        for (lo, hi), _ in intervals
        if -2 < lo <= hi < 2
    ]
    if len(conjugates) != 4:
        raise ArithmeticError("Expected four neutral trace roots")
    previous = False
    for stride in range(1, 12034):
        cosines_twice = [evaluate(2 * stride) for evaluate in conjugates]
        if any(2 * lo <= SCALE <= 2 * hi for lo, hi in cosines_twice):
            raise ArithmeticError(f"Interval leaves an undecided threshold at {stride}")
        success = all(2 * lo > SCALE for lo, _ in cosines_twice)
        if previous and success:
            if stride != 12033:
                raise ArithmeticError(f"Unexpected consecutive pair ending at {stride}")
            print(f"First consecutive successful neutral arc tests: {stride - 1}, {stride}.")
            return
        previous = success
    raise ArithmeticError("Expected a pair before the end of the scan")


if __name__ == "__main__":
    main()
