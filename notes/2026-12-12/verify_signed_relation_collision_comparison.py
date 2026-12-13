"""Exact checks for the independent-block and translated-witness bounds."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product


def block_law(block, primary, secondary, p, q):
    law = Counter({(0, 0): 1})
    for i in block:
        extended = law.copy()
        for (u, v), count in law.items():
            extended[((u + primary[i]) % p, (v + secondary[i]) % q)] += count
        law = extended
    return law


def collision_costs(law):
    primary = Counter()
    for (u, _), count in law.items():
        primary[u] += count
    base = sum(count * count for count in primary.values())
    joint = sum(count * count for count in law.values())
    total = sum(law.values()) ** 2
    return Fraction(base, total), Fraction(joint, total)


def block_difference(law, q):
    increments = Counter()
    for (u, v), count in law.items():
        for (w, z), other in law.items():
            increments[(v - z) % q if u == w else 0] += count * other
    return increments


def check_blocks(blocks, primary, secondary, p, q, conditional):
    sums = Counter({0: 1})
    for block in blocks:
        increments = block_difference(block_law(block, primary, secondary, p, q), q)
        extended = Counter()
        for subtotal, count in sums.items():
            for increment, multiplicity in increments.items():
                extended[(subtotal + increment) % q] += count * multiplicity
        sums = extended
    rhs = Fraction(sums[0], sum(sums.values()))
    assert conditional <= rhs, (blocks, conditional, rhs)
    return conditional == rhs


def check_witnesses(primary, secondary, p, q, conditional):
    m = len(primary)
    count = 0
    for size in (2, 3):
        exponent = (2 * 4 ** (size - 1) - 1) * (size * (size - 1) + 1)
        lhs = conditional ** exponent
        for tail in combinations(range(1, m), size - 1):
            sites = (0, *tail)
            width = m - tail[-1]
            secondary_law = block_law(range(width), [0] * m, secondary, p, q)
            _, ordinary = collision_costs(secondary_law)
            for tail_signs in product((-1, 1), repeat=size - 1):
                signs = (1, *tail_signs)
                at_primary = sum(sign * primary[i] for i, sign in zip(sites, signs))
                at_secondary = sum(sign * secondary[i] for i, sign in zip(sites, signs))
                if at_primary % p == 0 and at_secondary % q:
                    assert lhs <= ordinary
                    count += 1
    return count


def check_all_differences(primary, secondary, p, q, conditional):
    count = improvements = 0
    m = len(primary)
    for sites in ((0,), (0, 1), (0, 2, 4), (0, 1, 2, 3), (0, 1, 3, 5)):
        base, joint = collision_costs(block_law(sites, primary, secondary, p, q))
        mass = base - joint
        if not mass:
            continue
        width = m - max(sites)
        colors = []
        for shift in range(width):
            translated = {i + shift for i in sites}
            for occupied in colors:
                if translated.isdisjoint(occupied):
                    occupied.update(translated)
                    break
            else:
                colors.append(translated)
        exponent = mass / (len(colors) + mass)
        _, ordinary = collision_costs(block_law(range(width), [0] * m, secondary, p, q))
        assert conditional ** exponent.denominator <= ordinary ** exponent.numerator
        count += 1
        improvements += mass > Fraction(2, 4 ** len(sites))
    return count, improvements


def main():
    block_checks = equalities = witness_checks = 0
    aggregate_checks = larger_masses = 0
    for p, q in ((3, 5), (5, 7), (7, 7), (7, 11)):
        for x, y in product(range(1, p), range(1, q)):
            m = 7
            primary = [pow(x, i, p) for i in range(m)]
            secondary = [pow(y, i, q) for i in range(m)]
            law = block_law(range(m), primary, secondary, p, q)
            base, joint = collision_costs(law)
            conditional = joint / base
            layouts = (
                (range(m),),
                (range(2), range(2, 5), range(5, m)),
                (range(0, m, 2), range(1, m, 2)),
                ((0, 3), (2, 6)),
            )
            for blocks in layouts:
                equalities += check_blocks(blocks, primary, secondary, p, q, conditional)
                block_checks += 1
            witness_checks += check_witnesses(primary, secondary, p, q, conditional)
            checked, larger = check_all_differences(primary, secondary, p, q, conditional)
            aggregate_checks += checked
            larger_masses += larger
    assert 0 < equalities < block_checks and witness_checks > 0
    assert 0 < larger_masses <= aggregate_checks
    print(f"{block_checks} block comparisons ({equalities} equalities), "
          f"{witness_checks} translated-witness bounds, and {aggregate_checks} "
          f"aggregate bounds ({larger_masses} above the two-pattern mass) passed.")


if __name__ == "__main__":
    main()
