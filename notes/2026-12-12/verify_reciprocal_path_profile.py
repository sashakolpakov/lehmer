"""Count the stabilized starts of long binary paths at Lehmer's Salem number."""

from fractions import Fraction


POLYNOMIAL = (1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1)
MAX_DEFICIT = 7
EXTRA = 12


def power_coordinates(count):
    degree = len(POLYNOMIAL) - 1
    powers = [tuple(int(i == j) for i in range(degree)) for j in range(degree)]
    while len(powers) < count:
        recent = powers[-degree:]
        powers.append(tuple(-sum(c*v[i] for c, v in zip(POLYNOMIAL, recent))
                            for i in range(degree)))
    return powers


def encoded_powers(count):
    powers = power_coordinates(count)
    radix = 1 + 4 * sum(max(map(abs, vector)) for vector in powers)
    return [sum(c * radix**i for i, c in enumerate(vector)) for vector in powers]


def word_set(powers):
    points = {0}
    for value in powers:
        points |= {z+value for z in points}
    return points


def main():
    lower = Fraction(47, 40)
    upper = Fraction(1177, 1000)
    evaluate = lambda x: sum(c*x**i for i,c in enumerate(POLYNOMIAL))
    assert evaluate(lower) < 0 < evaluate(upper)
    assert (lower-1)*lower**EXTRA > lower
    powers = encoded_powers(MAX_DEFICIT+2*EXTRA+1)
    low_copy = word_set(powers[EXTRA:2*EXTRA])
    high_copy = word_set(powers[:EXTRA])
    center = {0}
    previous = 0
    before_previous = 0
    for deficit in range(MAX_DEFICIT+1):
        low_copy |= {z+powers[2*EXTRA+deficit] for z in low_copy}
        high_copy |= {z+powers[EXTRA+deficit] for z in high_copy}
        center |= {z+powers[EXTRA+deficit] for z in center}
        starts = len(low_copy & high_copy)-1
        expected = 2**(deficit+1)-1 + (20 if deficit == 7 else 0)
        assert starts == expected
        assert len(center) == 2**(deficit+1)
        paths = starts - 2*previous + before_previous
        count = starts - previous
        print(f"deficit {deficit}: {starts} starts, {paths} paths of this size, "
              f"{count} paths at least this size")
        previous, before_previous = starts, previous


if __name__ == "__main__":
    main()
