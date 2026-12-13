"""Check the seven-digit clique and its prime-field obstruction using exact arithmetic."""

from math import isqrt


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right))


def difference_set(points):
    return {subtract(left, right) for left in points for right in points}


def native_seven_digits():
    points = {(0, 0, 0, 0)}
    power = (1, 0, 0, 0)
    for _ in range(7):
        points |= {tuple(a + b for a, b in zip(point, power)) for point in points}
        a, b, c, d = power
        # T^4 = T^3 + T^2 + T - 1 in the quartic order.
        power = (-d, a + d, b + d, c + d)
    return points


def reduce_points(points, root, prime):
    return {
        sum(coefficient * pow(root, i, prime) for i, coefficient in enumerate(point)) % prime
        for point in points
    }


def binary_support(root, width, prime):
    points = {0}
    power = 1
    for _ in range(width):
        points |= {(point + power) % prime for point in points}
        power = power * root % prime
    return points


def main():
    native = native_seven_digits()
    enlarged = native | {(-2, 1, 4, 5), (-1, 2, 2, 3)}
    differences = difference_set(native)
    assert (len(native), len(differences), len(enlarged)) == (116, 1267, 118)
    assert difference_set(enlarged) == differences

    prime, root, order = 13751, 3250, 6875
    assert all(prime % divisor for divisor in range(2, isqrt(prime) + 1))
    assert order == 5**4 * 11
    assert pow(root, order, prime) == 1
    assert all(pow(root, order // factor, prime) != 1 for factor in (5, 11))
    squared = root**2 % prime
    assert squared == 1732
    assert (squared**4 - squared**3 - squared**2 - squared + 1) % prime == 0
    reduced = reduce_points(native, squared, prime)
    clique = reduce_points(enlarged, squared, prime)
    assert len(reduced) == 116 and len(clique) == 118
    assert reduced == binary_support(squared, 7, prime)
    assert len(reduced)**2 <= prime < len(clique)**2
    even_part = (1 + pow(root, 4, prime) + pow(root, 6, prime)) % prime
    assert even_part == 5684
    assert (even_part + pow(root, 5, prime) + pow(root, 11, prime)) % prime == root
    full = binary_support(root, 14, prime)
    assert full == {(even + root * odd) % prime for even in reduced for odd in reduced}
    assert len(full) == 9157
    print("Native binary support 116, signed differences 1267, clique 118.")
    print("At p=13751 and x=3250, the 116 by 116 product has 9157 distinct sums.")


if __name__ == "__main__":
    main()
