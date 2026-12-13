"""Count binomial products giving ordinary words at three specified prime marks."""


def multiply(left, right):
    """Use the basis 1, alpha with alpha squared equal to 1 minus alpha."""
    a, b = left
    c, d = right
    return a * c + b * d, a * d + b * c - b * d


def count_returns(width, prime, root):
    assert (root * root + root - 1) % prime == 0
    powers = [(1, 0)]
    for _ in range(1, width):
        a, b = powers[-1]
        powers.append((b, a - b))

    ordinary = {(0, 0)}
    for a, b in powers:
        ordinary |= {(u + a, v + b) for u, v in ordinary}
    field_values = {(a + root * b) % prime for a, b in ordinary}
    assert len(field_values) == len(ordinary)

    binomials = [(a + 1, b) for a, b in powers[1:]]
    factors = [(a + b * root) % prime for a, b in binomials]
    inverses = [pow(value, -1, prime) for value in factors]
    native_count = extra_count = 0
    native_values = set()
    extra_values = set()
    max_native_degree = 0
    min_extra_degree = width * width
    max_extra_degree = 0
    degree, mask, residue = 0, 0, 1

    for index in range(1 << len(factors)):
        if index:
            bit = index & -index
            position = bit.bit_length() - 1
            mask ^= bit
            adding = bool(mask & bit)
            degree += (position + 1) * (1 if adding else -1)
            multiplier = factors[position] if adding else inverses[position]
            residue = residue * multiplier % prime
        if residue not in field_values:
            continue

        # For this quadratic, the log house exceeds 0.4. The radial bound
        # excludes any native match above width + 18.
        if degree <= width + 18:
            value = (1, 0)
            selected = mask
            while selected:
                bit = selected & -selected
                value = multiply(value, binomials[bit.bit_length() - 1])
                selected ^= bit
            assert (value[0] + value[1] * root) % prime == residue
            if value in ordinary:
                native_count += 1
                native_values.add(residue)
                max_native_degree = max(max_native_degree, degree)
                continue
        extra_count += 1
        extra_values.add(residue)
        min_extra_degree = min(min_extra_degree, degree)
        max_extra_degree = max(max_extra_degree, degree)

    return (len(ordinary), native_count, extra_count, len(native_values),
            len(native_values | extra_values), max_native_degree,
            min_extra_degree, max_extra_degree)


if __name__ == "__main__":
    for mark in [(21, 2097169, 234275), (22, 4194409, 749395),
                 (23, 8388841, 1280530)]:
        print(mark, count_returns(*mark))
