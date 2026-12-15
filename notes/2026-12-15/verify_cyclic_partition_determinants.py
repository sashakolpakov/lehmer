# /// script
# dependencies = ["python-flint>=0.8"]
# ///
"""Check the cyclic reconstruction for all signed hosts through degree three."""

from collections import Counter, defaultdict
from itertools import product

from flint import fmpz_mat, fmpz_poly, nmod_mat, nmod_poly


PRIME = 26029


def normalized_partition(multiplier, width):
    words = [0]
    power = 1
    for _ in range(width):
        words += [(word + power) % PRIME for word in words]
        power = power * multiplier % PRIME
    labels = {}
    return tuple(labels.setdefault(word, len(labels)) for word in words)


def cyclic_classes():
    classes = defaultdict(list)
    for x in range(1, PRIME):
        partition = normalized_partition(x, 4)
        if len(set(partition)) == 16:
            continue
        if any(pow(x, i, PRIME) == 1 for i in range(1, 19)):
            continue
        classes[partition].append(x)
    return {tuple(group) for group in classes.values()}


def polynomial_labels():
    labels = {}
    for d in range(1, 4):
        for constant in (-1, 1):
            for middle in product((-1, 0, 1), repeat=d - 1):
                host = fmpz_poly([constant, *middle, 1])
                for factor, _ in host.factor()[1]:
                    residues = nmod_poly(list(map(int, factor.coeffs())), PRIME)
                    roots = tuple(sorted(int(x) for x, _ in residues.roots()))
                    assert len(roots) == factor.degree()
                    if not factor.is_cyclotomic():
                        assert roots not in labels or labels[roots] == factor
                        labels[roots] = factor
    return labels


def moment_determinant(group, width):
    rows = [[sum(pow(x * y, j, PRIME) for j in range(width)) % PRIME
             for y in group] for x in group]
    return int(nmod_mat(rows, PRIME).det())


def shift_gram(factor, width):
    coeffs = list(map(int, factor.coeffs()))
    matrix = fmpz_mat([[coeffs[j - i] if 0 <= j - i < len(coeffs) else 0
                        for j in range(width)] for i in range(width - factor.degree())])
    return int((matrix * matrix.transpose()).det())


def powered_coefficients(group, factor, width):
    poly = nmod_poly([1], PRIME)
    for x in group:
        poly *= nmod_poly([-pow(x, width, PRIME), 1], PRIME)
    centered = [(int(c) + PRIME // 2) % PRIME - PRIME // 2 for c in poly.coeffs()]
    d = factor.degree()
    companion = fmpz_mat([[int(i == j + 1) if j < d - 1 else -factor[i]
                           for j in range(d)] for i in range(d)])
    assert fmpz_poly(centered) == (companion ** width).charpoly()


def main():
    groups = cyclic_classes()
    labels = polynomial_labels()
    assert groups == set(labels)
    assert Counter(map(len, groups)) == {2: 2, 3: 12}
    print('Classes by size:', sorted(Counter(map(len, groups)).items()))
    for width, expected in ((6, 16), (7, 32)):
        results = []
        for group, factor in labels.items():
            denominator = moment_determinant(group, len(group))
            value = moment_determinant(group, width) * pow(denominator, -1, PRIME) % PRIME
            assert value == shift_gram(factor, width)
            powered_coefficients(group, factor, width)
            results.append((value, len(group)))
        assert min(results) == (expected, 3)
        print(f'Width {width}: minimum {expected}, minimizing degree 3')


if __name__ == '__main__':
    main()
