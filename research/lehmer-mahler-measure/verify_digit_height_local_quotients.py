"""Exact scalar and thickened quotient covering at simple and multiple roots."""

from itertools import product
from math import comb, prod


def add(left, right, moduli):
    return tuple((a + b) % modulus for a, b, modulus in zip(left, right, moduli))


def shifted_power(z, exponent, moduli):
    return tuple(
        comb(exponent, j) * z ** (exponent - j) % modulus if j <= exponent else 0
        for j, modulus in enumerate(moduli)
    )


def ideal_of_polynomial(polynomial, z, moduli):
    """Generate the ideal (P) in the Taylor presentation by P, tP, ..., t^(k-1)P."""
    k = len(moduli)
    value = [0] * k
    for i, coefficient in enumerate(polynomial):
        for j, digit in enumerate(shifted_power(z, i, moduli)):
            value[j] += coefficient * digit
    generators = [
        tuple(0 if j < i else value[j - i] % moduli[j] for j in range(k))
        for i in range(k)
    ]
    zero = (0,) * k
    ideal = {zero}
    queue = [zero]
    for current in queue:
        for generator in generators:
            target = add(current, generator, moduli)
            if target not in ideal:
                ideal.add(target)
                queue.append(target)
    return ideal


def coset_table(moduli, ideal):
    labels = {}
    representatives = []
    for word in product(*(range(modulus) for modulus in moduli)):
        if word in labels:
            continue
        label = len(representatives)
        representatives.append(word)
        for member in ideal:
            labels[add(word, member, moduli)] = label
    assert len(labels) == prod(moduli)
    return labels, representatives


def minimum_height(moduli, ideal, z, width):
    labels, representatives = coset_table(moduli, ideal)
    size = len(representatives)
    moves = []
    for j in range(width):
        step = shifted_power(z, j, moduli)
        moves.append([labels[add(row, step, moduli)] for row in representatives])
    for height in range(max(moduli) + 1):
        support = {0}
        for move in moves:
            # [0,2q] translates the signed digit interval without changing coverage.
            current = support
            expanded = set(support)
            for _ in range(2 * height):
                current = {move[label] for label in current}
                expanded.update(current)
            support = expanded
            if len(support) == size:
                return height
    raise AssertionError("Powers must generate the finite quotient additively")


def check_tower(polynomial, prime, z, k, widths, expected_indices):
    assert sum(c * z**j for j, c in enumerate(polynomial)) % prime == 0
    degree = len(polynomial) - 1
    moduli = tuple(prime ** (k - j) for j in range(k))
    actual_indices = []
    for level in range(1, k + 1):
        stage = moduli[-level:]
        ideal = ideal_of_polynomial(polynomial, z, stage)
        actual_indices.append(prod(stage) // len(ideal))
    assert actual_indices == expected_indices
    records = []
    for n in widths:
        assert n >= k * degree
        full = minimum_height(moduli, {(0,) * k}, z, n)
        layer_heights = []
        for j in range(k):
            stage = moduli[j:]
            ideal = ideal_of_polynomial(polynomial, z, stage)
            layer_heights.append(minimum_height(stage, ideal, z, n - j * degree))
        cost = sum(q * sum(map(abs, polynomial)) ** j for j, q in enumerate(layer_heights))
        assert layer_heights[0] <= full <= cost
        records.append((n, full, tuple(layer_heights)))
    return records


def check_repeated_factor_isolators():
    """Check all isolating polynomial identities over a split finite field."""
    prime = 19
    polynomial = (-1, -1, 1)
    other_factor = (1, 1)
    roots = (5, 15)

    def multiply(left, right):
        result = [0] * (len(left) + len(right) - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                result[i + j] = (result[i + j] + a * b) % prime
        return tuple(result)

    def power(base, exponent):
        value = (1,)
        for _ in range(exponent):
            value = multiply(value, base)
        return value

    def divide_linear(word, root):
        quotient = [0] * (len(word) - 1)
        carry = 0
        for i in range(len(quotient) - 1, -1, -1):
            carry = (word[i + 1] + root * carry) % prime
            quotient[i] = carry
        assert (word[0] + root * carry) % prime == 0
        return tuple(quotient)

    source = multiply(power(polynomial, 2), other_factor)
    count = 0
    for j in range(4):
        exponent = 4 - j
        stage = multiply(power(other_factor, 2), power(polynomial, j))
        for root in roots:
            isolator = power(source, 2)
            for _ in range(exponent):
                isolator = divide_linear(isolator, root)
            normalized = power(divide_linear(polynomial, root), exponent)
            assert multiply(stage, normalized) == isolator
            for target in roots:
                value = sum(c * target**i for i, c in enumerate(normalized)) % prime
                expected = pow(2 * root - 1, exponent, prime) if target == root else 0
                assert value == expected
            count += 1
    return count


def main():
    fixtures = (
        # phi and its simple linear prime above 11.
        ((-1, -1, 1), 11, 4, 2, (4, 5, 7, 9), [11, 121]),
        # Ramification at the discriminant of Q(sqrt(5)).
        ((-1, -1, 1), 5, 3, 2, (4, 5, 7), [5, 25]),
        # Conductor two in the nonmaximal order Z[sqrt(5)].
        ((-5, 0, 1), 2, 1, 3, (6, 7, 9), [2, 8, 32]),
        # A Salem polynomial with two neutral embeddings, at a simple root.
        ((1, -1, -1, -1, 1), 17, 10, 2, (8, 9, 12), [17, 289]),
    )
    count = 0
    for polynomial, prime, z, k, widths, indices in fixtures:
        records = check_tower(polynomial, prime, z, k, widths, indices)
        count += len(records)
        print(f"p={prime}, z={z}, indices={indices}, (width, full height, layers)={records}")
    print(f"All {count} exact covering heights satisfy the scalar lower and successive-layer upper bounds.")
    print(f"Verified {check_repeated_factor_isolators()} repeated-factor isolators at both conjugates.")


if __name__ == "__main__":
    main()
