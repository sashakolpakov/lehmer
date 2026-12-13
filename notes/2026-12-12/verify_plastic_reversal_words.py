"""Check two unique plastic-base words with the same reversed reading at every width >= 9."""

from itertools import product

LOWER, UPPER, SCALE = 13247, 13248, 10000
SEEDS = ("000000101", "111110100")
PERIOD = "1010010100101"
ZERO = (0, 0, 0)


def update(carry, digit):
    a, b, c = carry
    return c + digit, a + c, b


def value(bits):
    carry = ZERO
    for bit in bits:
        carry = update(carry, int(bit))
    return carry


def can_finish(carry):
    a, b, c = carry
    low = a * SCALE**2 + min(b * LOWER, b * UPPER) * SCALE + min(c * LOWER**2, c * UPPER**2)
    high = a * SCALE**2 + max(b * LOWER, b * UPPER) * SCALE + max(c * LOWER**2, c * UPPER**2)
    return low <= 4 * SCALE**2 and high >= -4 * SCALE**2


def advance(states, bit):
    counts = {}
    for carry, count in states.items():
        for alternative in (0, 1):
            new = update(carry, int(bit) - alternative)
            if can_finish(new):
                counts[new] = min(2, counts.get(new, 0) + count)
    return counts


def main():
    assert LOWER**3 - LOWER * SCALE**2 - SCALE**3 < 0 < UPPER**3 - UPPER * SCALE**2 - SCALE**3
    assert 4 * (LOWER - SCALE) > SCALE
    assert value(SEEDS[0]) != value(SEEDS[1])
    assert value(SEEDS[0][::-1]) == value(SEEDS[1][::-1])
    words = ["".join(digits) for digits in product("01", repeat=9)]
    for seed in SEEDS:
        assert sum(value(word) == value(seed) for word in words) == 1
        states = {ZERO: 1}
        for bit in seed:
            states = advance(states, bit)
        checks = []
        for _ in range(4):
            for bit in PERIOD:
                states = advance(states, bit)
                assert states[ZERO] == 1
            checks.append(states)
        assert checks[2] == checks[3]
        print(seed, "states after three periods:", len(checks[2]), "same states after four")
    print("All widths from nine onward certified by the repeating carry states.")


if __name__ == "__main__":
    main()
