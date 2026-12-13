"""Verify an interior rectangle for the positive pair of Lehmer power readings."""

SCALE = 10**10
Q_LOW = 8_501_371_309
Q_HIGH = 8_501_371_310
MAX_WIDTH = 15
COLUMNS = 410
ROWS = 8100
MARGIN = 3 * SCALE // 8000


def scaled_lehmer_polynomial(x):
    coefficients = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
    return sum(c * x**i * SCALE ** (10 - i) for i, c in enumerate(coefficients))


def covered_cells(center_low, center_high, half_width, contraction, count):
    radius = half_width * contraction // SCALE - MARGIN
    denominator = 2 * half_width
    lower = (center_high - radius + half_width) * count
    upper = (center_low + radius + half_width) * count
    return max(0, -(-lower // denominator)), min(count, upper // denominator)


def main():
    assert scaled_lehmer_polynomial(Q_LOW) > 0 > scaled_lehmer_polynomial(Q_HIGH)
    lower = [SCALE]
    upper = [SCALE]
    for _ in range(2 * MAX_WIDTH):
        lower.append(lower[-1] * Q_LOW // SCALE)
        upper.append(-(-upper[-1] * Q_HIGH // SCALE))

    # Each entry bounds the two coordinates of one signed translation, in ticks.
    translations = [(0, 0, 0, 0)]
    occupied = [0] * COLUMNS
    missing = []
    for i in range(MAX_WIDTH):
        plus = [(x + lower[i], X + upper[i], y + lower[2*i], Y + upper[2*i])
                for x, X, y, Y in translations]
        minus = [(x - upper[i], X - lower[i], y - upper[2*i], Y - lower[2*i])
                 for x, X, y, Y in translations]
        translations = plus + minus
        width = i + 1
        for x, X, y, Y in translations:
            left, right = covered_cells(x, X, 3 * SCALE // 5, lower[width], COLUMNS)
            if left >= right:
                continue
            bottom, top = covered_cells(y, Y, 9 * SCALE // 20, lower[2*width], ROWS)
            if bottom >= top:
                continue
            mask = ((1 << (top - bottom)) - 1) << bottom
            for column in range(left, right):
                occupied[column] |= mask
        missing.append(COLUMNS * ROWS - sum(column.bit_count() for column in occupied))

    print("Uncovered closed cells through each width:", missing)
    print(f"Certified inward margin on every side: {MARGIN}/{SCALE}")
    assert missing[-1] == 0


if __name__ == "__main__":
    main()
