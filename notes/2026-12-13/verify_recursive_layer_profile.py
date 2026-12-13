"""Certify the simultaneous fixed-weight fiber bounds with integer interval arithmetic."""

from bisect import bisect_right


def certify():
    grid = 4000
    precision = 8192
    scale = grid * precision
    half = grid // 2
    short = 274
    budget = 719 * scale // 1000
    extra = (scale + 4999) // 5000

    # At grid index i the normalized weight is between i/grid and (i+1)/grid.
    # All entropy comparisons and profile entries use integer units of 1/scale.
    # The bit length of i^precision locates precision*log_2(i) between adjacent integers.
    xlogx = [0] + [i * (pow(i, precision).bit_length() - 1) for i in range(1, grid + 1)]

    def mix_bounds(total, left):
        # Bounds in the common scale for (total/grid)*h(left/total).
        delta = xlogx[total] - xlogx[left] - xlogx[total - left]
        return max(0, delta - total), delta + total

    ent = [mix_bounds(grid, i) for i in range(half + 1)]
    assert ent[2*short][1] + 2*short*precision < budget
    entropy_lower = [lo for lo, hi in ent]
    for j in range(1, half+1):
        # Entropy is increasing up to weight one half.
        entropy_lower[j] = max(entropy_lower[j], entropy_lower[j-1])
    profile = [0] * (half + 1)
    for i in range(short, half + 1):
        hi = min(half, i + 1)
        h_upper = ent[hi][1]
        # For each distance bin j this stores the largest possible common-fiber
        # exponent minus the entropy from choosing the remaining common sites.
        prefix = [-(4 * scale)] * (i + 1)
        for j in range(short, i + 1):
            first = max(0, i-j-1)
            last = min(half, hi-j)
            assert first <= last < i
            common = max(profile[first:last+1])
            perspective_lower = mix_bounds(grid-2*j-2, i-j-1)[0] if j+1 < i else 0
            prefix[j] = max(prefix[j-1], common - perspective_lower)

        def sufficient(c):
            q = bisect_right(entropy_lower, h_upper - c + extra)
            if q >= i:
                # Use the full fixed-weight layer.
                q = hi
            # Rounding the two block counts moves the normalized distance by O(1/m).
            last = min(i, q*(grid-q)//grid + 1)
            return last < short or 2*h_upper - 2*c + prefix[last] < budget

        lower, upper = extra, h_upper + extra
        assert sufficient(upper)
        while upper - lower > 1:
            middle = (lower + upper) // 2
            if sufficient(middle):
                upper = middle
            else:
                lower = middle
        assert sufficient(upper)
        profile[i] = upper
    worst = max((profile[i] - i*precision, i) for i in range(short, half+1))
    assert 1500 * worst[0] < -scale
    print(f"Verified {half-short+1} layer intervals. Worst certified deficit in units of 1/{scale}: {-worst[0]}.")


if __name__ == '__main__':
    certify()
