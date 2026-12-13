"""Check a curved two-coordinate example of the weighted block construction."""

from bisect import bisect_right
from fractions import Fraction


def curved_digits():
    weights = (4, 5, 6, 7)
    delta = Fraction(1, 128)
    ratio = 512
    digits = []
    for lane, levels in enumerate((2, 1)):
        for level in range(1, levels + 1):
            for weight in weights:
                u = delta * weight / (4 * ratio**level)
                point = (1 + 2 * u, u + u**2)
                digits.append(point if lane == 0 else point[::-1])
    half_widths = tuple(delta / (64 * ratio**depth) for depth in (2, 1))
    return digits, half_widths


def largest_box_counts(points, widths):
    """Move the left side to an observed x, then scan sorted y coordinates."""
    xs = [point[0] for point in points]
    maximum_weight = maximum_count = 0
    for first, left in enumerate(xs):
        if first and left == xs[first - 1]:
            continue
        stop = bisect_right(xs, left + widths[0], lo=first)
        strip = sorted((y, mass) for _, y, mass in points[first:stop])
        bottom = weight = 0
        for top, (y, mass) in enumerate(strip):
            weight += mass
            while y - strip[bottom][0] > widths[1]:
                weight -= strip[bottom][1]
                bottom += 1
            maximum_weight = max(maximum_weight, weight)
            maximum_count = max(maximum_count, top - bottom + 1)
    return maximum_weight, maximum_count


def main():
    digits, half_widths = curved_digits()
    scale = 2 ** len(digits)
    points = [(Fraction(0), Fraction(0), scale)]
    for dx, dy in digits:
        points += [(x + dx, y + dy, mass // 2) for x, y, mass in points]
    assert sum(mass for _, _, mass in points) == 3 ** len(digits)
    widths = tuple(2 * width for width in half_widths)
    largest, count = largest_box_counts(sorted(points), widths)
    assert largest == scale
    assert count == 8
    print(f"{len(points)} subsets; largest box mass {Fraction(largest, scale)}; "
          f"largest number of words in one box {count}.")


if __name__ == "__main__":
    main()
