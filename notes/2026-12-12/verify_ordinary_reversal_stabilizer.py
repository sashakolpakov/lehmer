"""Certify site permutations preserving ordinary binary collisions at the marked widths."""

from collections import defaultdict

from flint import fmpq_mat, fmpz, fmpz_mat


POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
PRIME = (1 << 89) - 1
MARK = 73305401628558440997814828
WIDTH = 88


def power_coordinates(coefficients, length):
    degree = len(coefficients) - 1
    powers = [[int(i == j) for j in range(degree)] for i in range(degree)]
    while len(powers) < length:
        previous = powers[-degree:]
        powers.append([
            -sum(c * row[j] for c, row in zip(coefficients[:-1], previous))
            for j in range(degree)
        ])
    return powers


def check_mark():
    assert fmpz(PRIME).is_prime()
    assert PRIME.bit_length() - 1 == WIDTH
    assert sum(c * pow(MARK, j, PRIME) for j, c in enumerate(POLYNOMIAL)) % PRIME == 0
    order = (PRIME - 1) // 2
    assert pow(MARK, order, PRIME) == 1
    for factor, _ in fmpz(order).factor():
        assert pow(MARK, order // int(factor), PRIME) != 1
    assert WIDTH**10 * 6**(WIDTH - 1) < PRIME * 5**(WIDTH - 1)


def check_stabilizer(width):
    degree = len(POLYNOMIAL) - 1
    powers = power_coordinates(POLYNOMIAL, width)
    coordinates = fmpz_mat(powers)
    gram = fmpq_mat(coordinates.transpose() * coordinates)
    column = fmpq_mat(coordinates)
    ones = fmpq_mat([[1]] * width)
    projection = column * (gram.inv() * (column.transpose() * ones))
    classes = defaultdict(list)
    for site in range(width):
        classes[str(projection[site, 0])].append(site)
    assert set(map(tuple, classes.values())) == {
        tuple(sorted({i, width - 1 - i})) for i in range((width + 1) // 2)
    }

    sites = [i for i, value in enumerate(POLYNOMIAL) if value]
    assert 0 in sites and 1 in sites
    for start in range(degree):
        passing = []
        for mask in range(1 << len(sites)):
            images = []
            for bit, site in enumerate(sites):
                index = start + site
                if mask >> bit & 1:
                    index = width - 1 - index
                images.append(powers[index])
            if all(
                sum(POLYNOMIAL[site] * row[j] for site, row in zip(sites, images)) == 0
                for j in range(degree)
            ):
                passing.append(mask)
        assert passing == [0, (1 << len(sites)) - 1]
    print(f"Width {width}: {len(classes)} reflection orbits, two possible full symmetries.")
    print(f"Checked all {1 << len(sites)} orientations for each of {degree} signed shifts.")


if __name__ == "__main__":
    check_mark()
    for width in (WIDTH, 3071, 3072, 6143):
        check_stabilizer(width)
