"""Check the native Salem run formulas and enclose the entropy constant."""

from collections import Counter
from fractions import Fraction
from flint import arb, ctx


def evaluate(polynomial, x):
    value = 0
    for coefficient in reversed(polynomial):
        value = value*x + coefficient
    return value


def power_coordinates(polynomial, width):
    degree = len(polynomial)-1
    basis = [tuple(int(i == j) for i in range(degree)) for j in range(degree)]
    powers = list(basis)
    while len(powers) <= width:
        multiples = powers[-degree:]
        powers.append(tuple(-sum(c*v[i] for c, v in zip(polynomial, multiples))
                            for i in range(degree)))
    inverse = tuple(-polynomial[i+1] for i in range(degree))
    return powers, inverse


def run_lengths(support, step):
    counts = Counter()
    for z in support:
        if z-step in support:
            continue
        length = 1
        while z+length*step in support:
            length += 1
        counts[length] += 1
    return counts


def check_native(polynomial, lower, upper, width, prime=None, root=None):
    assert polynomial[-1] == polynomial[0] == 1
    assert evaluate(polynomial, lower) < 0 < evaluate(polynomial, upper)
    assert polynomial == polynomial[::-1]
    capacity = 1 + (1/(lower-1)).numerator // (1/(lower-1)).denominator
    assert capacity-1 < 1/(upper-1) < 1/(lower-1) < capacity
    powers, inverse = power_coordinates(polynomial, width)
    bound = 2 * (sum(max(map(abs, v)) for v in powers) + max(map(abs, inverse)))
    radix = 2*bound+1

    def encode(vector):
        return evaluate(vector, radix)

    values = [encode(v) for v in powers]
    backward = encode(inverse)
    support = {0}
    if prime is not None:
        assert evaluate(polynomial, root) % prime == 0
        assert (2*width)**(len(polynomial)-1)*upper**(width-1) < prime
        reduced = {0}
    observed = 0
    for j, step in enumerate(values[:width]):
        expanded = support | {z+step for z in support}
        # Along a run all intermediate sites are in the known support;
        # testing the next site only compares adjacent points to the step.
        left = run_lengths(support, backward)
        right = run_lengths(support, step)
        assert left == right
        assert max(left) <= capacity
        assert sum(left.values()) == len(expanded)-len(support)
        assert sum(h*freq for h, freq in left.items()) == len(support)
        observed = max(observed, max(left))
        if prime is not None:
            shift = pow(root, j, prime)
            for modular_step in (shift, pow(root, -1, prime)):
                mods = Counter()
                for z in reduced:
                    if (z-modular_step) % prime in reduced:
                        continue
                    h = 1
                    while (z+h*modular_step) % prime in reduced:
                        h += 1
                    mods[h] += 1
                assert mods == left
            reduced |= {(z+shift) % prime for z in reduced}
        support = expanded
    print(f"degree {len(polynomial)-1}, {width} widths: longest observed {observed}, capacity {capacity}")


def check_symmetric_run(polynomial):
    powers, _ = power_coordinates(polynomial, 31)
    assert tuple(c % 2 for c in powers[31]) == powers[0]
    assert powers[1] != powers[0]
    assert sum(polynomial) % 2 == 1
    words = {
        5: "111111111111100111011011001010",
        3: "111011100110101111111111101000",
        1: "001111100011111111111111110000",
    }
    for k, word in words.items():
        assert len(word) == 30
        signs = [2*int(bit)-1 for bit in word]
        for i in range(10):
            assert sum(e*v[i] for e, v in zip(signs, powers[1:])) == k*powers[0][i]
    print("Certified three width-30 words and the order-31 parity obstruction.")



def check_quantile_cost():
    # Integrate |k-(h-1)t| on k/h <= t <= (k+1)/h.
    for h in range(2, 101):
        cost = sum(Fraction(k*k+(h-1-k)**2, 2*h*h*(h-1)) for k in range(h))
        assert cost == Fraction(2*h-1, 6*h) < Fraction(1, 3)


def check_integral():
    ctx.prec = 100
    horizon = 14
    denominator = 512
    log_two = arb(2).log()
    lower_sum = arb(0)
    for i in range(1, horizon*denominator+1):
        t = arb(i)/denominator
        endpoint = ((log_two-(1+(-t).exp()).log())/t)**2
        lower_sum += endpoint/denominator
    # A(t)/t decreases and A(t) increases to log(2). The two tails
    # therefore lie between A(T)^2/T and log(2)^2/T.
    lower = 2*(lower_sum + horizon*endpoint)
    upper = 2*(lower_sum + (arb(1)/4-endpoint)/denominator + log_two**2/horizon)
    assert lower > arb(1038)/1000
    assert upper < arb(1040)/1000
    print(f"Certified entropy constant between {lower} and {upper}.")


if __name__ == "__main__":
    lehmer = [1, 1, 0, -1, -1, -1, -1, -1, 0, 1, 1]
    check_symmetric_run(lehmer)
    lower = Fraction(1176, 1000)
    upper = Fraction(11763, 10000)
    assert 2*(1/(upper-1)-5)-1 > Fraction(34, 100)
    s = arb(1763)/10000
    q = (1-s*s)*(2+s)/(3*s)
    assert q > 1 and q-1-q.log() > (arb(497)/100).log()
    check_native(lehmer, lower, upper, 16, 2**89-1, 73305401628558440997814828)
    check_native([1, 0, -1, -1, -1, 0, 1], Fraction(1401, 1000), Fraction(1402, 1000), 18)
    check_quantile_cost()
    check_integral()
